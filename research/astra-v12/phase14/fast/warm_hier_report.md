# V14 快速外部文献研究及双亲层次组件重组（独立诊断）

结论先行：在双亲质量已高且相异处多为巨大 prime 模块的开发数据上，保留共同有向弧的层次型重组非常快，但增益只有百分之一分量级，**不应将其升为下一正式提交候选**。若未来作为已经有两个同时预算内可行解的廉价尾部步骤，可考虑；不得为了此算子另外消耗两次完整求解时限。

## 1. 真正联网检索的基础文献及迁移

以下均为本轮实际公共网页检索获得的文献与 DOI，而非引用代码或他人参赛实现。关于论文的效果只指其所研究的 TSP，不外推到 2291A。

| 文献 / 可核查链接 | 机制、适用条件及复杂度 | 本题迁移与障碍 |
|---|---|---|
| Möbius, Freisleben, Merz, Schreiber (1999), *Combinatorial optimization by iterative partial transcription*, Phys. Rev. E 59, 4667, [DOI](https://doi.org/10.1103/PhysRevE.59.4667), [全文](https://arxiv.org/abs/cond-mat/9902034) | 在两个已经局部优化的解之间，互换有相同元素集合的部分序列，搜索差异子空间，结合多起点和热循环减少单次局部搜索的局限。标准 IPT 最坏二次寻找共同链（后续 GECCO 2021 的分析）。 | 两亲同集合区段即使绝对位置不同，仍可作为模块。不能使用对称 TSP 的反向边等价或仅比较局部弧成本；位置窗、累加账单、跨模块前驱必须保留。 |
| Mukhopadhyay, Whitley, Tinós (2021), *An efficient implementation of iterative partial transcription for the traveling salesman problem*, GECCO, pp.252–260, [DOI](https://doi.org/10.1145/3449639.3459368) | Extended Edge Table 查找重组组件，避免标准 IPT 从长度 4 到 n/2 的共同子链搜索开销。IPT 是 LKH 近似求解器重要步骤。 | 主要价值是高效组件发现，而不是解决硬预算；本题 N=500，二次发现组件只占很少时间，先保持简单 O(n²) 实现。 |
| Tinós, Whitley, Ochoa (2014), *Generalized asymmetric partition crossover (GAPX) for the asymmetric TSP*, GECCO, pp.501–508, [DOI](https://doi.org/10.1145/2576768.2598245) | 两条有向路径/巡回的并集图寻找拥有相容入口出口的组件。k 个可独立重组区提供 2^k 组合；ATSP 方向已纳入。 | 最贴切的 directed 参考。原文的弧可加费用独立性并不适用于顺序费用和硬预算；需额外携带入口/出口、完整块长、起点位置和资源标签。与旧纯 AB 圈枚举不能混为一谈。 |
| Tinós, Whitley, Ochoa (2020), *A New Generalized Partition Crossover for the Traveling Salesman Problem: Tunneling between Local Optima*, Evolutionary Computation 28(2), 255–288, [DOI](https://doi.org/10.1162/evco_a_00254), [作者存档](https://dspace.stir.ac.uk/retrieve/bf62628a-3c4a-4aaa-b8e0-4a92673f4e75/Gen_Partitition-crossover-ecj2019.pdf) | GPX2 寻找比 GPX / IPT 更多的可重组组件，普通可加 TSP 中 O(n) 选择 2^k 组合内最佳，和 LKH 多 trial 配合，在大型 TSP 有实证改进。 | 强区间阶层是另一种组件定义，允许内部次序和模块移位独立。真实分数非线性，不能把 GPX2 线性复杂度转成我题最优保证。 |
| Carvalho, Whitley (2025), *Dramatically Faster Partition Crossover for the Traveling Salesman Problem*, GECCO, pp.818–826, [DOI](https://doi.org/10.1145/3712256.3726465) | 最新 GPX3 以更快的 AB cycle 构造和更多可重组 AB cycle 扩展并集图空间；论文摘要明确 O(n) 和普通 TSP 效率优势。 | 组件发现不是当前 500 规模瓶颈；旧 AstraRecombine 已探索 AB 圈。若再研究，应聚焦解除组件间非独立性及合法补边，而非复制最新对称 TSP 圈实现。 |
| Nagata, Kobayashi (1999), *The Proposal and Evaluation of a Crossover for Traveling Salesman Problems: Edge Assembly Crossover*, [DOI](https://doi.org/10.11517/jjsai.14.5_848); 同作者 (2013), *A Powerful Genetic Algorithm Using Edge Assembly Crossover for the Traveling Salesman Problem*, INFORMS J. Computing 25(2), 346–363, [DOI](https://doi.org/10.1287/ijoc.1120.0506) | EAX 用父亲边组装指派松弛下的中间子代（可能多个子圈），再修补为巡回；2013 扩展加入局部 EAX 和组件组合局部搜索，维持种群多样性，在普通大规模 TSP 获优质结果。单个 AB 组装线性，合并子圈修补及多子代开销依候选策略变化。 | 双指派弧松弛中可借鉴先装配再条件修复，而非纯拒绝非 Hamilton 路径。难点：有向分量需找到合法插入方向，窗口由名次而非旅行时间决定，预算变动可由全局先后次序改变；修补不是简单最便宜边。旧 AstraRecombine 只接受连通结果；将修补作为新的条件决策图可能更有价值。 |
| Uno, Yagiura (2000), *Fast Algorithms to Enumerate All Common Intervals of Two Permutations*, Algorithmica 26, 290–309, [DOI](https://doi.org/10.1007/s004539910014) | 共同区间是两个排列中连续、元素集合相同的部分。三种枚举算法含 O(n²) 与 O(n+K)，K 为共同区间数。随机独立排列平均共同非平凡区间仅常数级。 | 直接为本方案提供表示思路。强区间定义为不与任何共同区间交叉，形成层次包含树；其节点允许位置跟随外层改变。没有外部源码复用。 |

## 2. 独立模型：有向共同区间层次树

给两条严格合法父路 A/B。先收缩两亲共用的最大同向连续弧，得到 m 个固定块，每块包含固定任务顺序、长度、输出量 O、输入单价和 P、内部 G/R/账单。无需反转子块。

在 A 块编号 0..m−1，B 中位置记 b[i]。区间 [l,r] 是共同区间，当且仅当 max b−min b=r−l。用嵌套双循环递推最小最大值 O(m²)。记 minStart[t] 为所有以 t 为右端的共同区间之最小左端，maxEnd[t] 类似。共同区间 [l,r] 强，当且仅当

- min over t∈[l,r−1] of minStart[t] ≥ l；
- max over t∈[l+1,r] of maxEnd[t] ≤ r。

否则存在一个共同区间从左或右切过它。不含单边交叉即强。固定 l 递增 r 可同时更新两个表达式，仍 O(m²)。强区间两两只能嵌套或不交。单块及全体均为强区间，因此排序后栈建树，其子节点覆盖母区间；两个父路中每个子节点连续。非叶最多两种局部子块排列（A/B 原次序）。如果一个节点的两亲子块顺序完全反向，任意连续子块的并也是共同区间；额外按固定平衡二分添加子节点，让反向顺序选择独立。若有 k 个可选择节点，生成至多 2^k 条候选，包含双亲。这里不限制新连接弧必须来自父亲。

**前驱保持定理。** 任意树上选取每节点 A 或 B 的子节点次序，展开固定叶块后是唯一遍历。如果一个原始前驱边位于同一叶内，原顺序由父亲保证；否则取两端叶的最低公共祖先，边跨越该祖先的两个子区。两亲本身合法、子区在两亲均连续，所以两种子区次序都尊重该边；在减小区间添加的反向二分节点也成立。故任意选择组合保持所有前驱。窗口未因此保证，需要在真实开始名次校验。

这比固定同位置的前缀切割或直接弧/位置指派环交换宽：内部子树可以选择 A 的序列而整个子树移动到 B 的名次，且其边界允许新有向连接。

## 3. 条件 Pareto DP

状态 F(node,start,first,last) 是固定起始任务名次条件下、具有相同首末任务的所有非支配标签 (G,R,C)。C 只含模块内部跨任务可变账单，固定账单 F0 单独加回。子节点顺序确定后，位置按前面子区的长度累加。叶中的所有任务按实际 start+offset 检验位置窗。

合并相邻两模块 U,V：

  G = G_U + G_V + gain(last_U,first_V)
  R = R_U + R_V + risk(last_U,first_V)
  C = C_U + C_V + O_U * P_V

整个模块输出量 O、输入单价和 P 及长度不随内部次序改变。这是原始真实账单恒等式，不是星形估计。依两亲序列合并不同的子块选择，记忆化相同 (node,start)。根加固定账单、检查预算并按真实分数比较。

**支配定理。** 对同节点、同 start 同首末任务标签 x,y，若 Cx≤Cy、Gx≥Gy、Jx≤Jy，其中 J=500000*C+B*R，则任意围绕 y 的可行完整扩展同样可围绕 x；首末接边相同，跨块费用相同，窗口位置和前驱均相同，可变账单不增、总风险费用指数不劣、分子不小，因此分数不劣。可安全丢弃 y。采用 128 位整数比较 J。若累计内部费用+固定账单已经超预算，也安全剪枝；其余未完成扩展费用非负。若所有状态完成且分数比较可判定，则返回树限制空间内最优；不意味着原问题全局最优。

最终候选采用仓库现有严格有界指数区间比较；只有下界严格超越旧上界或整数支配明确成立才替换；边界不明时保留当前。输出诊断记录 uncertain_comparisons。不把浮点分数比较当安全证明。

空间复杂度：共同区间矩阵 O(m²)，强树 O(m)，(node,start) O(n²)，每个可能前后端点 O(n²)，每个端点资源 Pareto 前沿最坏指数长。若每次合并两边标签数 L1,L2，直接两两配对 O(L1 L2)，朴素前沿扫描 O(前沿长)，所以不能宣称多项式精确。原型设每节点结果最大512标签、全部记忆标签24000、配对200万次上限；超限不保留不完整证书，而切换单标量、按首末端点取最佳 G/H−R/500000−(1+mu)C/B 的 DP，mu=0,1,4,16；另可用新实际 witness H 重算一次。128 位整数精确计算每次给定 H 与 mu 的线性值。该回退不保证真正非线性或预算最优；仅使用重新核查的完整可行路线改善。两个父亲始终保底。

伪代码：

  blocks ← shared_directed_runs(A,B)
  strong ← tree_of_common_intervals(blocks,A,B)
  optionally_refine_reverse_nodes(strong)
  best ← strictly_compare(A,B)
  try:
    labels ← solve(root,0,pareto)
    for complete feasible label: audit_and_offer(label)
  on resource cap:
    for multiplier in finite list:
      labels ← solve(root,0,scalar(multiplier,H))
      for complete feasible label: audit_and_offer(label)
  return best

## 4. 复现和实验（开发而非盲测）

从仓库根目录：

    mkdir -p phase14/bin
    g++ -std=c++17 -O3 phase14/fast/warm_hier.cpp -o phase14/bin/warm_hier
    taskset -c 4 python phase14/fast/warm_hier_check.py

CLI: `./phase14/bin/warm_hier parentA.out parentB.out < instance.in`，stdout 为 1-based 路线，stderr JSON。可选第 3 参数禁用反向平衡细化。输入父路线来自同一题并严格验收；这个工具**不是独立无 witness 完整求解程序**，也未计算父路线的生成成本。使用预存历史父路线仅供已揭晓开发诊断，不能用于竞赛算法。生产部署必须同一次运行内在线生成。

微型生成与独立枚举采用固定 random.Random(190151)，144 个 n=4..9 实例，生成两条合法排列及双方共有 DAG 边、覆盖父位置的窗、松紧预算。独立 Python 使用集合定义枚举所有共同区间、检查交叉并重建树，枚举受限全族，再以独立高精度原评分器核验。并非原问题全排列最优。

第一运行：144/144 精确受限结果匹配；1226 个合法子代、2707 个窗口拒绝、67 个预算拒绝，最大族 256；59 个例子优于两父，59 产生新子代。最终严格区间比较版本复测完全相同。

两个已揭晓开发比较来源：phase13/v47_vs_mixed_dev/r1 的 mixed 与 V47 输出、r1 和 r2 的 mixed 输出。各 35 对，共 70 对；每对单次重组。所有输出用原整数账单、高精度分数独立审计。

第一运行：mixed-v47 35/35合法，33次受限前沿完成，1次产生提升 +0.0121454，平均可选节点 6.257、其中位置可变节点 4.457；mixed两轮 35/35合法，34次受限前沿完成，1次提升 +0.0126594，平均可选节点 4.971、其中位置可变 3.657。共提升 +0.024805，最终严格区间比较版本复测分数完全相同（不确定比较0次），最大单次墙钟约 19.22ms（含输入、两父读取及输出，不含旧父路生成）。具体改善 D1-04 mixed/v47 +0.0121453872951、DS-05 mixed两轮 +0.0126593708039。这不是端到端基线公平对照，不折算官方分，也不能将小例 59/144 的表现外推。

## 5. 失败分析及后继重点

- 共同有向弧通常覆盖很多任务，但剩余块相对次序复杂，最大 prime 节点只有两种整组次序。少数局部模块自由度的重组几乎不可能跳出已有成熟解谷。
- 即便严格继承前驱，大量跨内部选择的实际位置窗不兼容，小例就有 2707 次窗拒绝。不能采用普通 TSP 的独立组件局部打分。
- 若父路生成需要单独运行两次，则这点收益远不能弥补时间。不将该算子直接引入正式 4.3s 方案。
- 下一步真正有希望的 EAX 类方向是允许松弛指派产生子圈/多段，而非要求双亲联合图有共同连续模块：条件 DP 选择有向切口+补边，同时计算每段窗口的可行起始区间及固定资源；不同阶段逐渐释放部分差边。此方向必须区别于旧 AstraBlocks 强制高质量边收缩并重新搜索、旧 AstraRecombine 纯 AB 圈；目前未证实收益，不应该声称已实现。
- 另一个潜在扩展是将一个逆序线性节点的数个子区间全排列（不同子区对之间不可能存在前驱），但窗口、费用和局部标量选择仍约束；仅在子节点很少时可用 subset DP。对于占大头的 prime 节点不能用此论证。

文件为独立新增项，未更改 main_908.cpp 或任何冻结程序。
