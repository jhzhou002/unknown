# **基于调控程序偏离的开放集细胞类型注释框架**  
## *GRN-Guided Open-Set Cell Type Annotation with scNym / scDeepSort Backbone*

---

## 1. 研究背景与动机（Research Background and Motivation）

单细胞 RNA 测序（scRNA-seq）技术使得跨组织、跨条件、跨平台的大规模细胞类型注释成为可能。近年来，大量深度学习方法在**已知细胞类型（closed-set）注释准确率**上取得了显著进展。

然而，绝大多数现有方法**默认所有查询细胞均属于已知类别**，这一假设在真实应用中往往不成立。实际数据中常见以下情况：

- **真实未知（novel）细胞类型**
- **稀有或过渡状态细胞**
- **由批次、平台或实验条件差异引起的 domain shift**

在这些情况下，强行将未知细胞分配到最近的已知类别，可能导致严重的生物学误判。因此，**一个可靠的细胞类型注释系统不仅要“注释”，还要“知道自己何时不知道”**。

---

## 2. 问题定义：开放集（Open-Set）细胞类型注释

我们将细胞类型注释问题形式化为一个 **开放集识别（open-set recognition）问题**。

给定：

- 带标签的参考数据集  

$$
\mathcal{D}_{\text{ref}} = \{(x_i, y_i)\}, \quad y_i \in \mathcal{C}_{\text{known}}
$$

- 查询数据集  

$$
\mathcal{D}_{\text{query}} = \{x_j\}
$$

其中 $$\mathcal{C}_{\text{known}}$$ 表示训练阶段出现过的已知细胞类型集合。目标是学习一个函数：

$$
f(x) =
\begin{cases}
y \in \mathcal{C}_{\text{known}}, & \text{若 } x \text{ 与某一已知细胞类型匹配} \\\\
\text{unknown}, & \text{否则}
\end{cases}
$$

一个理想的开放集方法应当能够：

- 准确注释 **已知细胞**
- 稳健识别 **真实未知细胞**
- 避免将 **domain shift** 错误判为 unknown

---

## 3. 现有未知细胞识别方法及其局限性

当前单细胞未知细胞识别方法主要基于 **基因表达空间（expression space）**，可分为三类：

### 3.1 基于概率的不确定性方法

- 最大 softmax 概率（MSP）

$$
\mathrm{MSP}(x) = 1 - \max_k p(y=k \mid x)
$$

- 预测熵（Entropy）

$$
H(x) = -\sum_{k} p_k \log p_k
$$

该类方法假设模型对未知样本会表现出高不确定性，但在跨平台或跨批次场景下，**domain shift 也会导致高熵预测**。

---

### 3.2 基于嵌入空间的距离方法

在低维嵌入空间中，利用距离或密度估计进行未知检测，例如：

- 最近类中心距离
- 局部离群因子（LOF）
- 类条件 Mahalanobis 距离

典型定义如下：

$$
D_{\text{embed}}(x) = \min_c (z_x - \mu_c)^{\mathsf T} \Sigma_c^{-1} (z_x - \mu_c)
$$

其中 $$z_x$$ 为细胞嵌入表示，$$\mu_c, \Sigma_c$$ 分别为类别 $$c$$ 的均值和协方差。

**问题在于**：表达嵌入高度依赖技术条件，距离增大并不一定意味着新细胞类型。

---

### 3.3 方法层面的核心局限

> **仅依赖表达空间的不确定性或距离，难以区分“真实未知”与“domain shift”。**

这也是当前开放集注释方法在实际应用中可靠性不足的根本原因。

---

## 4. 方法动机：引入调控程序（GRN）作为第二证据空间

基因表达是细胞状态的直接表型，但同时也容易受到技术噪声影响。相比之下，**转录因子调控程序（regulons / GRNs）**：

- 更接近细胞身份的 **机制层级**
- 在一定程度上对技术噪声更鲁棒
- 对新细胞类型或新调控状态更敏感

因此，我们提出：

> **将未知细胞识别从“单一表达空间”扩展为“表达空间 + 调控空间”的双证据框架。**

---

## 5. 方法总览（Method Overview）

整体框架包含三部分：

1. **表达空间证据**
   - 预测不确定性（entropy / MSP）
   - 嵌入空间 OOD 分数（Mahalanobis 距离）

2. **调控空间证据**
   - 基于 GRN/regulon 活性的偏离程度（GRN deviation）

3. **校准融合与拒识决策**
   - 在校准集上进行标准化与阈值控制
   - 输出 known 或 unknown

---

## 6. 数据拆分策略（防止信息泄漏）

为确保方法的统计有效性与可解释性，我们采用三段式数据拆分：

- **Train-known**
  - 仅包含已知细胞类型
  - 用于训练 backbone 模型
  - 用于推断 GRN/regulon 结构

- **Calib-known**
  - 仅包含已知细胞
  - 用于分数融合与阈值校准

- **Test**
  - 包含已知与未知细胞
  - 未知细胞在训练与校准阶段完全缺失

---

## 7. 基础模型（Backbone Models）

### 7.1 scNym（主 Backbone）

scNym 是一个 **半监督、域对抗的神经网络模型**，用于跨实验细胞类型注释。其核心优势包括：

- 利用 **未标注 target 数据结构**
- 通过 **MixUp / MixMatch** 提高泛化能力
- 通过 **域对抗训练** 学习 domain-invariant 表示
- 具有较好的概率校准特性，适合拒识任务

在本研究中，scNym 作为**表示学习与初始注释模型**，提供：

- 预测概率 $$p(y|x)$$
- 嵌入表示 $$z_x$$



---

## 8. 表达空间未知分数（Expression-Side Scores）

### 8.1 不确定性分数（Entropy）

$$
H(x) = -\sum_{k} p_k \log p_k
$$

---

### 8.2 嵌入空间 OOD 分数（Mahalanobis）

$$
D_{\text{embed}}(x) = \min_c (z_x - \mu_c)^{\mathsf T} \Sigma_c^{-1} (z_x - \mu_c)
$$

---

## 9. 调控空间未知分数（GRN-Side Scores）

### 9.1 Regulon 推断（Train-known）

仅在 Train-known 上使用 pySCENIC 推断 regulon 结构，避免信息泄漏。

---

### 9.2 GRN 偏离分数（Regulon Centroid Distance）

设细胞的 regulon 活性向量为 $$R_x$$，已知类别 $$c$$ 的 regulon 中心为 $$R_c$$，则：

$$
D_{\text{grn}}(x) = \min_c \lVert R_x - R_c \rVert_2
$$

---

## 10. 分数融合与未知判定（Fusion and Rejection）

在 Calib-known 上对所有分数进行 robust 标准化：

$$
\tilde{D}_{\text{embed}}, \quad \tilde{D}_{\text{grn}}, \quad \tilde{H}
$$

融合得分定义为：

$$
s(x) = \alpha \tilde{D}_{\text{embed}}(x)
+ \beta \tilde{D}_{\text{grn}}(x)
+ \gamma \tilde{H}(x)
$$

阈值通过分位数确定：

$$
t = \mathrm{Quantile}_{1-\delta}\Big( s(x) \mid x \in \mathrm{Calib\text{-}known} \Big)
$$

判定规则：

$$
s(x) > t \Rightarrow \text{unknown}
$$

其中 $$\delta$$ 控制已知细胞的误拒识率（FUR）。

---

## 11. 实验协议与评估指标（Experimental Protocols）

### 11.1 实验协议

- **Protocol-1：LOCTO（留一类未知）**
- **Protocol-2：跨数据集 + 留类未知**
- **Protocol-3：仅 domain shift（评估 FUR）**

---

### 11.2 评估指标

- 已知注释：Macro-F1（主），Accuracy（辅）
- 未知识别：AUROC、AUPRC、TPR@FPR
- 风险控制：False Unknown Rate（FUR）

---

## 12. 可解释性分析（Interpretability）

- **表达层**：基于 scNym 的 integrated gradients，识别驱动预测的关键基因
- **调控层**：分析 unknown 细胞偏离的关键 regulons / TF programs
- **案例分析**：结合 marker genes 与通路富集，解释潜在新细胞身份

---

## 13. 预期贡献（Expected Contributions）

1. 提出一个 **GRN-guided 的开放集细胞注释框架**
2. 提高未知细胞识别的可靠性并降低 domain-shift 误拒识
3. 提供基于调控程序的机制层解释，而非仅模型置信度
