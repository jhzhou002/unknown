# pySCENIC 和 scNym 原理详解

## 一、pySCENIC

### 1、目标

从单细胞表达数据中推断基因调控网络（GRN），再根据这些网络在每个细胞里的活性来识别稳定的细胞状态。SCENIC 的核心思路是：先从表达数据中找 TF 与候选靶基因的关系，再用 motif 信息筛出更可能的直接调控关系，最后在每个细胞中评估这些 regulon 的活性。

### 1.1 三个概念

**TF（转录因子）**：像“开关管理员”，能影响很多基因开/关。
**target gene（靶/目标基因）**：被某个 TF 影响的基因。
**regulon**：一个 TF + 它可能直接调控的一批目标基因；在 SCENIC 里，regulon 作为一个 gene set 来处理。

可以这样记：

- TF = 主管
- target gene = 员工
- regulon = 一个主管和他的团队

------

## 2、原理

### 2.1 第一步：先找“经常一起变化”的基因

SCENIC 先用 **GENIE3** 找出：哪些基因和某个转录因子经常一起变化。

GENIE3 的本质是：
用 TF 的表达去预测其他基因的表达，并给每个 TF-target gene 关系一个权重。它基于随机森林回归，因此可以学习较复杂、非线性的关系。

通俗理解：

> 先看谁总是一起出现、一起升高或降低。

但要注意：

**一起变化 ≠ 真调控。**
因为共表达模块里可能有很多假阳性和间接关系，所以不能只停在这一步。SCENIC 论文也明确指出，仅基于共表达得到的模块可能包含很多 false positives 和 indirect targets。

------

### 2.2 第二步：再看 DNA 上有没有它的“座位”

这一步用 **RcisTarget**。

RcisTarget 会检查这些候选目标基因附近的调控区域，是否富集该 TF 的结合序列，也就是 **motif**。也可以理解为：

> TF 喜欢坐的“DNA 座位样式”。

如果候选基因附近真的富集了这个 TF 对应的 motif，那么这些基因就更像是这个 TF 的**直接靶基因**。RcisTarget 会保留 motif 富集显著的模块，并进一步剪掉没有 motif 支持的间接 targets。

这一步的作用就是：

> 把“只是一起变化”进一步缩小为“更可能真的直接调控”。

另外，SCENIC 的正式流程主要保留了**正相关 targets**。
对于负相关、直接抑制型关系，作者在这篇论文中没有纳入主流程，因为这些模块较少，且 motif enrichment 较弱，整体质量较差。

------

### 2.3 第三步：最后看每个细胞里这个 regulon 有没有整体活跃

这一步用 **AUCell**。

AUCell 的输入是一个 gene set，输出是这个 gene set 在**每个细胞**中的活性分数（AUC）；在 SCENIC 里，这些 gene sets 就是 regulons，也就是 **TF + 它的 putative targets**。

AUCell 不是盯着某一个基因，而是看：

> 某个 regulon 里的整组基因，在这个细胞里是不是整体排在表达较高的位置。

更具体地说，AUCell 会先在**每个细胞内部**把所有基因按表达量排序，然后检查该 regulon 的基因是否在排序前端富集。它计算的是 recovery curve 的 AUC，不是简单把 target 基因表达量求和，也不是按权重加权求和。

#### 为什么 AUCell 不是直接求和？

因为它想判断的是：

> 这套调控程序是不是整体被打开了

而不是：

> 某几个靶基因表达值加起来大不大

所以 AUCell 更关心的是：

- regulon 基因在这个细胞里**出现得早不早**
- 是否**整体富集在高表达前列**

这样做有几个优点：

1. **更抗 dropout**
   因为它看的是整组基因，不容易被单个基因测不到所影响。SCENIC 论文明确提到，regulon 是作为整体被打分，因此对 drop-outs 更稳健。
2. **不依赖绝对表达单位**
   AUCell 基于每个细胞内部的基因排名，因此相对不依赖表达单位和归一化方式。
3. **更适合描述细胞状态**
   因为细胞状态通常不是由单个基因决定，而是由一整套调控程序共同定义。

------

### 2.4 AUCell 的输出是什么？

AUCell 最后会得到一个 **cell × regulon 的矩阵**。
更准确地说：

- 每一列/行代表一个 regulon
- 每一行/列代表一个细胞
- 每个格子表示：**这个 regulon 在这个细胞中的 AUC 活性分数**

论文中明确写到，AUCell 的输出是“each gene-set in each cell”的 AUC 矩阵；在 SCENIC 里，这些 gene-set 就是 regulons。

进一步地，SCENIC 将其总结成 regulon activity matrix：

- 连续值版本：**AUC activity matrix**
- 二值版本：根据阈值把 regulon 判为 active/inactive，得到 **binary activity matrix**。

#### 一个细胞只有一个 AUC 分数吗？

不是。
**一个细胞会对应多个 regulon 的 AUC 分数。**

也就是说，一个细胞通常不是只被一个 regulon 控制，而是可能同时有多个 regulon 活跃。最终分析时，不是把所有 regulon 分数加权求和成一个总分，也不是只取最高的一个，而是保留该细胞在所有 regulon 上的“活性谱”。

------

### 2.5 总结

**SCENIC 的逻辑可以概括为：**

> 先找共表达
> → 再用 motif 过滤掉不太像直接调控的关系
> → 最后按 regulon 的整体活性来理解每个细胞

这也是论文图 1a 的主线：GENIE3/GRNBoost 建共表达模块，RcisTarget 识别 motif enrichment 并得到 direct targets，AUCell 计算每个细胞中每个 regulon 的活性。

------

### 2.6 SCENIC 适合回答什么问题？

SCENIC 更适合回答：

- 哪些 TF 在驱动某个细胞状态？
- 这个细胞群背后的调控程序是什么？
- 哪些 regulon 在不同细胞群中活跃？
- 哪些 TF 可能是关键调控因子？

它的重点不是“自动给细胞命名”，而是：

> **解释细胞为什么会呈现这种状态**

论文也提到，基于 regulon activity matrix 的聚类可以识别 cell types 和 cell states，并且 regulon 层面的表示在一些场景下更稳健，甚至有助于减弱 batch effect / technical bias。

------

## 二、scNym

### 1、目标

scNym 是一个**半监督、带对抗训练的神经网络**，目的是把一个已经标注好的实验中的细胞身份，迁移到一个新的、没标注的实验里。论文中明确写到，target dataset 的 ground truth labels 只用于评估，不参与训练；训练时利用的是无标签 target data，通过 MixMatch 半监督学习和 domain adversary 来提升 annotation transfer。

通俗理解：

- 训练集 = 已贴好工牌的老员工
- 目标集 = 新来的、没贴工牌的人
- scNym = 根据老员工和新员工的整体情况，给新员工贴工牌

------

### 1.1 背景：为什么需要 scNym？

传统自动注释方法通常是：

> 用有标签参考集训练
> → 直接去预测新数据

问题在于，新旧数据常常不一样：

- 年龄不同
- 刺激条件不同
- 测序平台不同
- 批次不同

这就叫 **domain shift（域偏移）**，也就是“数据分布变了”。

scNym 的创新点在于：

> 训练时不只看有标签训练集，也把没标签的目标集一起考虑进去

这样能让模型更适应这些生物学和技术差异。论文中明确指出，scNym 使用 unlabeled target data，通过 MixMatch semi-supervision 和 domain adversarial training 提升跨域泛化能力。

------

## 2、原理

### 2.1 半监督学习：目标数据没有人工标签怎么办？

办法是：先给目标细胞生成 **pseudolabel（临时标签）**。

论文写得很明确：
在每次训练迭代里，scNym 会先用当前分类模型对无标签目标细胞做预测，生成 pseudolabel。

#### pseudolabel 不是随便给的

它不是拍脑袋给的，而是：

> 模型先根据训练集学到“什么样的表达模式像 T / B / NK”，
> 再用当前模型去看目标细胞，给出一个当前预测。

所以 pseudolabel 可以理解为：

> **模型当前基于训练集知识，对目标细胞做出的粗略判断**

------

### 2.2 pseudolabel 的形式

pseudolabel 更准确地说，不是一个硬性的细胞类型名字，而是一个**概率分布**。例如：

- T cell: 0.8
- NK cell: 0.2
- B cell: 0.0

可以简写成：

> **0.8 T cell + 0.2 NK cell**

也就是说：

- 最终展示时，常常取最高概率那个类别作为预测标签
- 但训练时真正重要的是这一整组概率分布

论文也提到，训练完成后 scNym 会输出 target cells 在所有训练集类别上的 probability distribution，而最大概率值可以作为 classification confidence。

------

### 2.3 MixUp / MixMatch：混合训练到底在学什么？

在每个训练迭代中，scNym 会：

1. 从训练集采样有标签细胞
2. 从目标集采样无标签细胞
3. 给目标细胞生成 pseudolabel
4. 将细胞表达谱和标签一起按比例混合

论文中写到，MixUp 会对两个样本做加权平均：



其中
$$

Mix_\lambda(x,x')=\lambda x+(1-\lambda)x'
$$
 λ 来自 Beta 分布。scNym 里默认α = 0.3。

对于无标签目标细胞，先用模型预测得到 pseudolabel，再进入 MixMatch。

#### 这一步的直觉

假设：

- 一个训练集细胞，真实标签是 T
- 一个目标细胞，pseudolabel 是 0.8 T + 0.2 NK

混合后：

- 表达谱是两者的加权平均
- 标签也一起按比例混合

所以模型学习的不是：

> “这个细胞绝对就是 T”

而是：

> “这个表达模式更靠近 T，但也可能带有一点 NK 的特征”

论文明确说，这样做是为了让模型学习一个更一般化的表示，允许在已观测到的细胞状态之间进行 interpolation。

#### 为什么这样不会太容易被带偏？

因为：

1. 真实标签仍然是主监督
2. pseudolabel 是软标签，不是硬标签
3. 混合后标签也是软的
4. 模型学的是“表达模式和类别概率的连续关系”，不是死记具体样本点

论文也指出，MixUp 会让模型在样本之间平滑插值，从而把决策边界推离高密度区域，改善泛化能力和 calibration。

------

### 2.4 Domain adversarial training：为什么还要加“对抗训练”？

除了 cell type classifier，scNym 还训练一个 **domain adversary**。

这个对手模型专门做一件事：

> 判断一个细胞来自训练集还是目标集

而 scNym 主模型会反过来努力让这个 adversary 更难分辨来源。论文中写到，分类模型会更新自己的 embedding，使得 adversary 更难预测 domain-of-origin，从而学到一个 domain-adapted embedding。

通俗理解：

- 一个网络负责“分细胞类型”
- 一个网络负责“猜数据来自哪个实验”
- 主模型努力把后者搞糊涂

这样，同一种细胞即使来自不同平台、不同批次、不同条件，也会在 embedding 里更靠近。

------

### 2.5 “有把握的目标细胞”是怎么定义的？

这是 **pseudolabel thresholding** 的思路。

论文中写到，scNym 使用 **maximum class probability** 作为 confidence score；在一种可选训练配置里，设置最小 pseudolabel confidence 阈值 (\tau = 0.9)，当最高类别概率超过 0.9 时，才把该目标细胞视为 high-confidence pseudolabel。

也就是说：

- 如果预测是 `T=0.93, NK=0.05, B=0.02`，就算高置信度
- 如果预测是 `T=0.55, NK=0.35, B=0.10`，就不算高置信度

#### 高置信度目标细胞会怎么用？

高置信度 pseudolabel 会更积极地参与半监督和对抗训练；低置信度目标细胞则会被更谨慎地使用，避免模型被不确定样本带偏。论文还展示了 pseudolabel thresholding 能帮助识别 target set 中的新细胞类型。

------

### 2.6 模型最开始的 pseudolabel 不准怎么办？

这是半监督方法里一个很核心的问题。

答案是：

> **最开始确实可能不准，但 scNym 不是先猜一次就不改了，而是迭代更新。**

也就是说：

1. 先用训练集学出一个初步分类器
2. 用这个分类器给目标集打 pseudolabel
3. 用真实标签 + 目标集信息继续训练
4. 模型逐步适应目标域
5. 再生成更靠谱的 pseudolabel

因此：

- 前期 pseudolabel：比较粗
- 中期 pseudolabel：逐步改善
- 后期 pseudolabel：更稳定

训练过程中对目标集的预测，不是最终结果，而是**服务于继续训练的临时结果**；训练结束后再跑一次，才是最终正式输出。论文里也明确写到，目标集真实标签只用于 evaluation，而目标集无标签数据在训练中参与了 iterative learning。

------

### 2.7 训练中已经看过目标集，最后再预测一次，不算重复吗？

表面看像重复，其实不是同一件事。

#### 训练中的预测

是为了生成 pseudolabel、计算损失、继续更新模型参数。
可以理解成“草稿”。

#### 训练后的预测

是在模型已经训练完成、参数稳定后，对目标集做出的正式输出。
可以理解成“定稿”。

因为训练中模型一直在变，所以：

- 前期预测和后期预测本来就可能不同
- 最终预测通常更可靠

------

### 2.8 scNym 的输出是什么？

训练完成后，scNym 会给每个目标细胞输出：

1. 各个细胞类型的概率分布
2. 概率最高的那个类型作为预测标签
3. 最高概率值作为该细胞的置信度分数

论文中明确写到，after training，scNym predictions provide a probability distribution across all cell types in the training set；most likely class 的 probability mass 可作为 intuitive metric of classification confidence。

------

### 2.9 scNym 适合回答什么问题？

scNym 更适合回答：

- 新数据里的这个细胞属于什么类型？
- 如何把参考图谱中的标签迁移到目标数据？
- 在不同批次、平台、条件下，如何做更稳健的 annotation transfer？

它的重点是：

> **自动注释 / 标签迁移**

而不是像 SCENIC 那样主要解释“背后谁在调控”。

------

## 三、SCENIC 和 scNym 的区别

### 1、核心问题不同

**SCENIC：回答“为什么这个细胞会这样？”**
重点在于 TF、regulon、调控程序、细胞状态。

**scNym：回答“这个细胞到底是谁？”**
重点在于标签迁移、概率预测、自动注释。

------

### 2、输入不同

**SCENIC：**

- 输入：单细胞表达矩阵
- 不要求已有标签

**scNym：**

- 输入：有标签训练集 + 无标签目标集
- 依赖训练集已有细胞类型标签

------

### 3、输出不同

**SCENIC 输出：**

- regulon
- 每个细胞中的 regulon 活性
- 候选关键 TF
- 细胞状态相关的调控程序

**scNym 输出：**

- 每个目标细胞的预测标签
- 各类别概率分布
- 每个细胞的置信度

------

## 四、一句话总结

### SCENIC

**表达矩阵 → 共表达推断 → motif 过滤 → regulon 活性打分 → 找关键 TF 和细胞状态**

### scNym

**有标签训练集 + 无标签目标集 → pseudolabel → 混合训练 → 域对抗适配 → 输出细胞类型标签和置信度**

------

## 五、最容易记住的版本

### 如果你问：

**“这个细胞为什么会处于这种状态？”**
优先想到 **SCENIC**

### 如果你问：

**“这个细胞应该被标成什么类型？”**
优先想到 **scNym**

