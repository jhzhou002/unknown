import os
# 强制关闭 Dask 的新版查询规划器，解决 generator 长度报错
os.environ["DASK_DATAFRAME__QUERY_PLANNING"] = "False"

import sys
import numpy as np
import pandas as pd
import scanpy as sc
import multiprocessing
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import cdist
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, roc_curve

from arboreto.algo import grnboost2
from pyscenic.utils import modules_from_adjacencies
from pyscenic.prune import prune2df, df2regulons
from ctxcore.rnkdb import FeatherRankingDatabase
from pyscenic.aucell import aucell

# =====================================================================
# 0. 路径与环境严格配置
# =====================================================================
current_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in locals() else os.getcwd()
scnym_path = os.path.join(current_dir, "scnym")
sys.path.insert(0, scnym_path)

from scnym.api import scnym_api

db_dir = os.path.join(current_dir, "pyscenic_dbs")
tf_path = os.path.join(db_dir, "allTFs_hg38.txt")
motif_path = os.path.join(db_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
feather_path = os.path.join(db_dir, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")

def main():
    print("="*60)
    print("  Ablation Study: Expression vs. Regulation vs. Fusion  ")
    print("="*60)

    # ---------------------------------------------------------
    # 1. 真实数据预处理
    # ---------------------------------------------------------
    print("\n>>> [1/6] 加载并预处理数据...")
    sc.settings.verbosity = 0
    adata = sc.datasets.pbmc3k()
    adata.var_names_make_unique()
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], inplace=True)
    adata = adata[adata.obs.n_genes_by_counts < 2500, :]
    adata = adata[adata.obs.pct_counts_mt < 5, :].copy()
    sc.pp.normalize_total(adata, target_sum=1e6)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2500)
    adata = adata[:, adata.var.highly_variable].copy()
    adata.raw = adata
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.leiden(adata, resolution=0.5)

    cluster_map = {'0': 'T_cells', '1': 'Monocytes', '2': 'B_cells', '3': 'NK_cells', 
                   '4': 'Dendritic_cells', '5': 'Megakaryocytes', '6': 'Unknown_1', '7': 'Unknown_2'}
    adata.obs['ground_truth'] = adata.obs['leiden'].map(cluster_map).astype(str)
    adata = adata.raw.to_adata() 

    # ---------------------------------------------------------
    # 2. 数据集切分
    # ---------------------------------------------------------
    print("\n>>> [2/6] 数据集拆分...")
    known_classes = ['T_cells', 'Monocytes', 'B_cells', 'NK_cells']
    unknown_classes = ['Dendritic_cells', 'Megakaryocytes'] 
    adata_subset = adata[adata.obs['ground_truth'].isin(known_classes + unknown_classes)].copy()
    adata_known = adata_subset[adata_subset.obs['ground_truth'].isin(known_classes)].copy()
    adata_unknown = adata_subset[adata_subset.obs['ground_truth'].isin(unknown_classes)].copy()

    indices = np.arange(adata_known.n_obs)
    train_idx, temp_idx = train_test_split(indices, test_size=0.4, random_state=42, stratify=adata_known.obs['ground_truth'])
    calib_idx, test_known_idx = train_test_split(temp_idx, test_size=0.5, random_state=42, stratify=adata_known.obs['ground_truth'].iloc[temp_idx])

    adata_subset.obs['scnym_label'] = adata_subset.obs['ground_truth'].astype(str)
    adata_subset.obs.loc[adata_subset.obs.index[calib_idx], 'scnym_label'] = 'Unlabeled'
    adata_subset.obs.loc[adata_subset.obs.index[test_known_idx], 'scnym_label'] = 'Unlabeled'
    adata_subset.obs.loc[adata_unknown.obs.index, 'scnym_label'] = 'Unlabeled'

    # ---------------------------------------------------------
    # 3. 提取表达空间特征 (scNym)
    # ---------------------------------------------------------
    print("\n>>> [3/6] 提取表达空间特征 (scNym)...")
    scnym_out_dir = os.path.join(current_dir, "scnym_outputs")
    scnym_api(adata=adata_subset, task='train', groupby='scnym_label', config='no_new_identity', out_path=scnym_out_dir)
    scnym_api(adata=adata_subset, task='predict', key_added='scnym_prediction', config='no_new_identity', trained_model=scnym_out_dir, out_path=scnym_out_dir)

    embed_key = [k for k in adata_subset.obsm.keys() if 'scnym' in k.lower() and 'prob' not in k.lower()][0]
    conf_keys = [k for k in adata_subset.obs.keys() if 'scnym' in k.lower() and ('conf' in k.lower() or 'prob' in k.lower())][0]
    X_embed = np.array(adata_subset.obsm[embed_key])
    entropy_scores = 1.0 - adata_subset.obs[conf_keys].values.astype(float) 

    # ---------------------------------------------------------
    # 4. 提取调控空间特征 (pySCENIC) - 预计耗时 ~20 分钟
    # ---------------------------------------------------------
    print("\n>>> [4/6] 提取调控空间特征 (pySCENIC)...")
    tf_df = pd.read_csv(tf_path, sep='\t', header=None)
    tfs_in_data = [tf for tf in tf_df[0].tolist() if tf in adata_subset.var_names]
    df_expr_all = pd.DataFrame(adata_subset.X.toarray() if hasattr(adata_subset.X, 'toarray') else adata_subset.X, 
                               index=adata_subset.obs_names, columns=adata_subset.var_names)
    df_expr_train = df_expr_all.iloc[train_idx]

    adjacencies = grnboost2(expression_data=df_expr_train, tf_names=tfs_in_data)
    modules = list(modules_from_adjacencies(adjacencies, df_expr_train))
    dbs = [FeatherRankingDatabase(feather_path, name="hg38")]
    regulons_df = prune2df(dbs, modules, motif_annotations_fname=motif_path, num_workers=4)
    regulons = df2regulons(regulons_df)
    R_matrix = aucell(df_expr_all, regulons).values

    # ---------------------------------------------------------
    # 5. 特征融合与独立训练 (消融实验核心)
    # ---------------------------------------------------------
    print("\n>>> [5/6] 执行消融实验评估...")
    class_centers_embed, class_covs_embed, class_centers_grn = {}, {}, {}
    train_adata = adata_subset[train_idx]
    
    for cls in known_classes:
        idx_cls = np.where(train_adata.obs['ground_truth'] == cls)[0]
        embed_cls = X_embed[train_idx][idx_cls]
        class_centers_embed[cls] = embed_cls.mean(axis=0)
        class_covs_embed[cls] = np.linalg.inv(np.cov(embed_cls.T) + np.eye(embed_cls.shape[1]) * 1e-4)
        class_centers_grn[cls] = R_matrix[train_idx][idx_cls].mean(axis=0)

    def calc_min_mahalanobis(X):
        dists = [cdist(X, [class_centers_embed[c]], metric='mahalanobis', VI=class_covs_embed[c]).flatten() for c in known_classes]
        return np.min(np.column_stack(dists), axis=1)

    def calc_min_cosine(R):
        R_smoothed = R + 1e-9
        dists = [cdist(R_smoothed, [class_centers_grn[c] + 1e-9], metric='cosine').flatten() for c in known_classes]
        return np.min(np.column_stack(dists), axis=1)

    D_embed_all = np.nan_to_num(calc_min_mahalanobis(X_embed))
    D_grn_all = np.nan_to_num(calc_min_cosine(R_matrix), nan=1.0)
    entropy_scores_clean = np.nan_to_num(entropy_scores, nan=1.0)

    # 拼接全特征矩阵: [0: D_embed, 1: D_grn, 2: Entropy]
    scores_matrix_all = np.column_stack([D_embed_all, D_grn_all, entropy_scores_clean])

    test_mask = np.zeros(adata_subset.n_obs, dtype=bool)
    test_mask[test_known_idx] = True
    test_mask[adata_subset.obs['ground_truth'].isin(unknown_classes)] = True
    
    calib_scores_full = scores_matrix_all[calib_idx]
    test_scores_full = scores_matrix_all[test_mask]
    test_labels = adata_subset.obs['ground_truth'][test_mask].isin(unknown_classes).astype(int).values

    def train_and_eval(features_calib, features_test):
        scaler = StandardScaler()
        model = LogisticRegression(class_weight='balanced', random_state=42)
        scaled_known = scaler.fit_transform(features_calib)
        scaled_ood = scaled_known + np.abs(np.random.normal(loc=1.5, scale=0.5, size=scaled_known.shape))
        X = np.vstack([scaled_known, scaled_ood])
        y = np.hstack([np.zeros(len(scaled_known)), np.ones(len(scaled_ood))])
        model.fit(X, y)
        probs = model.predict_proba(scaler.transform(features_test))[:, 1]
        return probs, roc_auc_score(test_labels, probs)

    # 实验 A：仅表达空间 (D_embed + Entropy) -> 索引 [0, 2]
    probs_exp, auc_exp = train_and_eval(calib_scores_full[:, [0, 2]], test_scores_full[:, [0, 2]])
    # 实验 B：仅调控空间 (D_grn) -> 索引 [1]
    probs_grn, auc_grn = train_and_eval(calib_scores_full[:, [1]], test_scores_full[:, [1]])
    # 实验 C：双空间融合 (Ours) -> 索引 [0, 1, 2]
    probs_fusion, auc_fusion = train_and_eval(calib_scores_full, test_scores_full)

    print("\n================ 消融实验结果 ================")
    print(f"1. 仅表达空间 Baseline (scNym Only) AUROC : {auc_exp:.4f}")
    print(f"2. 仅调控空间 (GRN Only) AUROC            : {auc_grn:.4f}")
    print(f"3. 双空间融合架构 (Ours Fusion) AUROC     : {auc_fusion:.4f}")
    print("==============================================")

    # ---------------------------------------------------------
    # 6. 生成科研级消融对比图
    # ---------------------------------------------------------
    print("\n>>> [6/6] 绘制消融实验对比图表...")
    plt.style.use('seaborn-v0_8-whitegrid')
    plt.figure(figsize=(8, 6))

    # 画三条 ROC 曲线
    fpr_exp, tpr_exp, _ = roc_curve(test_labels, probs_exp)
    fpr_grn, tpr_grn, _ = roc_curve(test_labels, probs_grn)
    fpr_fusion, tpr_fusion, _ = roc_curve(test_labels, probs_fusion)

    plt.plot(fpr_exp, tpr_exp, color='#1f77b4', lw=2, linestyle=':', label=f'Baseline: Expression Space (AUC = {auc_exp:.4f})')
    plt.plot(fpr_grn, tpr_grn, color='#2ca02c', lw=2, linestyle='-.', label=f'Variant: Regulatory Space (AUC = {auc_grn:.4f})')
    plt.plot(fpr_fusion, tpr_fusion, color='#d62728', lw=2.5, linestyle='-', label=f'Ours: Dual-Space Fusion (AUC = {auc_fusion:.4f})')
    
    plt.plot([0, 1], [0, 1], color='grey', lw=1, linestyle='--')
    plt.xlim([-0.02, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate', fontsize=12)
    plt.ylabel('True Positive Rate', fontsize=12)
    plt.title('Ablation Study: ROC Curve Comparison', fontsize=14, fontweight='bold')
    plt.legend(loc="lower right", fontsize=11, frameon=True, shadow=True)

    plt.tight_layout()
    save_path = 'Ablation_Study_ROC.png'
    plt.savefig(save_path, dpi=300)
    print(f"[*] 实验完成！精美对比图已保存为 {save_path}")

if __name__ == '__main__':
    multiprocessing.freeze_support()
    main()