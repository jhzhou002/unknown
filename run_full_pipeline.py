import os
# 【关键修复】：强制关闭 Dask 的新版查询规划器，解决 generator 长度报错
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

# 导入 pySCENIC 完整模块
from arboreto.algo import grnboost2
from pyscenic.utils import modules_from_adjacencies
from pyscenic.prune import prune2df, df2regulons
from ctxcore.rnkdb import FeatherRankingDatabase  # 【修复：使用 ctxcore 导入 Feather 数据库】
from pyscenic.aucell import aucell

# =====================================================================
# 0. 路径与环境严格配置 (已适配你的 v10 数据库)
# =====================================================================
current_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in locals() else os.getcwd()

# 检查 scNym 路径
scnym_path = os.path.join(current_dir, "scnym")
if not os.path.exists(scnym_path):
    raise FileNotFoundError(f"未找到 scNym 目录: {scnym_path}")
sys.path.insert(0, scnym_path)

try:
    from scnym.api import scnym_api
except ImportError as e:
    raise ImportError(f"scNym 导入失败: {e}")

# 检查数据库路径 (使用你的 v10 数据库文件名)
db_dir = os.path.join(current_dir, "pyscenic_dbs")
tf_path = os.path.join(db_dir, "allTFs_hg38.txt")
motif_path = os.path.join(db_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
feather_path = os.path.join(db_dir, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")

for p in [tf_path, motif_path, feather_path]:
    if not os.path.exists(p):
        raise FileNotFoundError(f"缺失关键数据库文件: {os.path.basename(p)}\n请确保它在 pyscenic_dbs 目录中。")

# =====================================================================
# 主函数封装 (解决 Windows 多进程锁死)
# =====================================================================
def main():
    print("="*60)
    print("  GRN-Guided Open-Set Cell Type Annotation (Full Pipeline)  ")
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

    # scNym 的 log(CPM+1) 归一化
    sc.pp.normalize_total(adata, target_sum=1e6)
    sc.pp.log1p(adata)

    # 保留 top 2500 高变基因
    sc.pp.highly_variable_genes(adata, n_top_genes=2500)
    adata = adata[:, adata.var.highly_variable].copy()
    adata.raw = adata

    # 聚类生成标签
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.leiden(adata, resolution=0.5)

    cluster_map = {
        '0': 'T_cells', '1': 'Monocytes', '2': 'B_cells', '3': 'NK_cells', 
        '4': 'Dendritic_cells', '5': 'Megakaryocytes', '6': 'Unknown_1', '7': 'Unknown_2'
    }
    adata.obs['ground_truth'] = adata.obs['leiden'].map(cluster_map).astype(str)
    adata = adata.raw.to_adata() # 还原非负表达阵

    # ---------------------------------------------------------
    # 2. 严格留一类防泄漏切分
    # ---------------------------------------------------------
    print("\n>>> [2/6] 数据集拆分 (已知类 vs 未知类)...")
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
    # 3. 表达空间：scNym 训练
    # ---------------------------------------------------------
    print("\n>>> [3/6] scNym 域对抗训练与特征提取...")
    scnym_out_dir = os.path.join(current_dir, "scnym_outputs")

    scnym_api(adata=adata_subset, task='train', groupby='scnym_label', config='no_new_identity', out_path=scnym_out_dir)
    scnym_api(adata=adata_subset, task='predict', key_added='scnym_prediction', config='no_new_identity', trained_model=scnym_out_dir, out_path=scnym_out_dir)

    embed_key = [k for k in adata_subset.obsm.keys() if 'scnym' in k.lower() and 'prob' not in k.lower()][0]
    conf_keys = [k for k in adata_subset.obs.keys() if 'scnym' in k.lower() and ('conf' in k.lower() or 'prob' in k.lower())][0]
    
    X_embed = np.array(adata_subset.obsm[embed_key])
    entropy_scores = 1.0 - adata_subset.obs[conf_keys].values.astype(float) # MSP

    # ---------------------------------------------------------
    # 4. 调控空间：完整 pySCENIC 推断 (极其耗时，请保持电脑供电)
    # ---------------------------------------------------------
    print("\n>>> [4/6] 完整 pySCENIC 调控网络推断启动...")
    
    # 加载真实 TF 列表
    tf_df = pd.read_csv(tf_path, sep='\t', header=None)
    tf_list = tf_df[0].tolist()
    tfs_in_data = [tf for tf in tf_list if tf in adata_subset.var_names]
    print(f"[*] 从数据库匹配到 {len(tfs_in_data)} 个转录因子用于推断。")

    expr_mat = adata_subset.X.toarray() if hasattr(adata_subset.X, 'toarray') else adata_subset.X
    df_expr_all = pd.DataFrame(expr_mat, index=adata_subset.obs_names, columns=adata_subset.var_names)
    df_expr_train = df_expr_all.iloc[train_idx]

    # GRN 推断 (共表达)
    print("    -> 正在计算 GRN 邻接矩阵 (基于随机森林)...")
    adjacencies = grnboost2(expression_data=df_expr_train, tf_names=tfs_in_data)
    modules = list(modules_from_adjacencies(adjacencies, df_expr_train))

    # CTX 剪枝 (结合 Feather 数据库去假阳性)
    print("    -> 正在利用 CisTarget 数据库进行 Motif 剪枝 (此步骤最耗内存和时间)...")
    dbs = [FeatherRankingDatabase(feather_path, name="hg38")]
    regulons_df = prune2df(
        dbs, 
        modules, 
        motif_annotations_fname=motif_path, 
        num_workers=4 # 提示：如果在 Windows 下这一步卡死或崩溃，可以尝试改为 num_workers=1
    )
    regulons = df2regulons(regulons_df)
    print(f"[*] 成功剪枝，最终获得 {len(regulons)} 个高置信度 Regulons。")

    # AUCell 活性打分
    print("    -> 正在计算 AUCell 活性矩阵...")
    auc_mtx = aucell(df_expr_all, regulons)
    R_matrix = auc_mtx.values

    # ---------------------------------------------------------
    # 5. 分数计算与自适应融合 (加入 NaN 终极防线版)
    # ---------------------------------------------------------
    print("\n>>> [5/6] 计算双证据空间距离并训练自适应判别器...")
    class_centers_embed, class_covs_embed, class_centers_grn = {}, {}, {}
    train_adata = adata_subset[train_idx]
    
    for cls in known_classes:
        idx_cls = np.where(train_adata.obs['ground_truth'] == cls)[0]
        
        embed_cls = X_embed[train_idx][idx_cls]
        class_centers_embed[cls] = embed_cls.mean(axis=0)
        cov = np.cov(embed_cls.T) + np.eye(embed_cls.shape[1]) * 1e-4
        class_covs_embed[cls] = np.linalg.inv(cov)
        
        grn_cls = R_matrix[train_idx][idx_cls]
        class_centers_grn[cls] = grn_cls.mean(axis=0)

    def calc_min_mahalanobis(X):
        dists = [cdist(X, [class_centers_embed[c]], metric='mahalanobis', VI=class_covs_embed[c]).flatten() for c in known_classes]
        return np.min(np.column_stack(dists), axis=1)

    def calc_min_cosine(R):
        # 【核心修复 1】：给向量加上 1e-9，彻底杜绝单细胞稀疏性导致的全 0 向量除以 0 报错
        R_smoothed = R + 1e-9
        dists = [cdist(R_smoothed, [class_centers_grn[c] + 1e-9], metric='cosine').flatten() for c in known_classes]
        return np.min(np.column_stack(dists), axis=1)

    D_embed_all = calc_min_mahalanobis(X_embed)
    D_grn_all = calc_min_cosine(R_matrix)
    
    # 【核心修复 2】：终极数学防线，强制清洗所有可能的 NaN 或 Inf 异常值
    D_embed_all = np.nan_to_num(D_embed_all, nan=np.nanmax(D_embed_all[np.isfinite(D_embed_all)]) if len(D_embed_all[np.isfinite(D_embed_all)]) > 0 else 0)
    D_grn_all = np.nan_to_num(D_grn_all, nan=1.0) # 余弦距离最大通常为 1.0
    entropy_scores_clean = np.nan_to_num(entropy_scores, nan=1.0)

    scores_matrix_all = np.column_stack([D_embed_all, D_grn_all, entropy_scores_clean])

    calib_scores = scores_matrix_all[calib_idx]
    test_mask = np.zeros(adata_subset.n_obs, dtype=bool)
    test_mask[test_known_idx] = True
    test_mask[adata_subset.obs['ground_truth'].isin(unknown_classes)] = True
    
    test_scores = scores_matrix_all[test_mask]
    test_labels = adata_subset.obs['ground_truth'][test_mask].isin(unknown_classes).astype(int).values

    # 训练融合逻辑回归
    scaler = StandardScaler()
    fusion_model = LogisticRegression(class_weight='balanced', random_state=42)
    
    scaled_known = scaler.fit_transform(calib_scores)
    scaled_ood = scaled_known + np.abs(np.random.normal(loc=1.5, scale=0.5, size=scaled_known.shape))
    fusion_model.fit(np.vstack([scaled_known, scaled_ood]), np.hstack([np.zeros(len(scaled_known)), np.ones(len(scaled_ood))]))
    
    calib_probs = fusion_model.predict_proba(scaled_known)[:, 1]
    thresh = np.quantile(calib_probs, 1 - 0.05) # 5% FUR
    test_ood_probs = fusion_model.predict_proba(scaler.transform(test_scores))[:, 1]

    auroc = roc_auc_score(test_labels, test_ood_probs)

    print("\n================= 最终评价指标 =================")
    print(f"权重分配 [D_embed(表达), D_grn(调控), Entropy]: {fusion_model.coef_[0]}")
    print(f"拒识阈值 (FUR 5%): {thresh:.4f}")
    print(f"开放集识别性能 (AUROC): {auroc:.4f}")
    print("================================================")

    # ---------------------------------------------------------
    # 6. 生成科研级可视化图表
    # ---------------------------------------------------------
    print("\n>>> [6/6] 绘制统计学评估图表...")
    plt.style.use('seaborn-v0_8-whitegrid')
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    known_probs = test_ood_probs[test_labels == 0]
    unknown_probs = test_ood_probs[test_labels == 1]

    sns.kdeplot(known_probs, fill=True, label='Known Classes', color='#1f77b4', ax=axes[0])
    sns.kdeplot(unknown_probs, fill=True, label='Unknown Classes (Novelty)', color='#d62728', ax=axes[0])
    axes[0].axvline(thresh, color='black', linestyle='--', label=f'Threshold (5% FUR)')
    axes[0].set_title('Distribution of GRN-Guided Fusion Scores')
    axes[0].set_xlabel('OOD Probability Score')
    axes[0].set_ylabel('Density')
    axes[0].legend()

    fpr, tpr, _ = roc_curve(test_labels, test_ood_probs)
    axes[1].plot(fpr, tpr, color='darkorange', lw=2, label=f'Dual-Space Fusion (AUC = {auroc:.4f})')
    axes[1].plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
    axes[1].set_xlabel('False Positive Rate')
    axes[1].set_ylabel('True Positive Rate')
    axes[1].set_title('Receiver Operating Characteristic (ROC)')
    axes[1].legend(loc="lower right")

    plt.tight_layout()
    plt.savefig('Full_Pipeline_Validation.png', dpi=300)
    print("[*] 流程结束！图表已保存为 Full_Pipeline_Validation.png")

if __name__ == '__main__':
    multiprocessing.freeze_support()
    main()