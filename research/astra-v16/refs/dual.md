# 指派、运输和资源约束路径文献核查

检索了 Crossref 与 arXiv，按标题链接定位论文。下列第 4 项仅核对大学库摘要，其余均读了原文相应段落。复杂度若写成“本题”是对迁移实现的估算。下列工作均没有给出 Astra 分数。

**1. 从条件交互成本获得指派界。** Li、Pardalos、Ramakrishnan、Resende，[Lower Bounds for the Quadratic Assignment Problem](https://www.mauricio.resende.info/doc/qapbnd.pdf)，§2.1、§3。标准 Gilmore–Lawler 界对给定设施及位置，把其余流量和距离反向排序求最小内积，再统一匹配。适合矩阵乘积型二次指派。矩阵行预排序后，填表和稠密指派各为 O(n³)，存储 O(n²)。本题费用按顺序成对计价，固定位置能把前后任务分组，固定任务与可移动任务的交互可精确入表。不同任务的条件最优排列可能互相矛盾，若双向计入同一对损失需要平分或分配系数。V11 的星形界已用相关思想，优先把可移动项建成能直接还原合法解的子问题。

**2. 用乘积变量表达两个占位的相容性。** Gonçalves 等，[Solving the Quadratic Assignment Problem on heterogeneous environment … Level 2 Reformulation and Linearization Technique](https://arxiv.org/abs/1510.02065)，§§3–4。用 0/1 变量乘约束，线性化乘积，并在等价项之间转移成本。小指派聚合成本后上送一层。适合一一对应和稠密交互。完整 RLT2 的三元系数有 Θ(n⁶) 项，每轮底层 Θ(n⁴) 个稠密指派按立方算法可到 O(n⁷)。本题仅针对出现过的冲突格对做稀疏化，如任务 i 在 t 和 j 在 u 与前驱矛盾时加互斥式。省略有效约束可得到较弱松弛，直接漏计原目标项却无此保证。RLT1 的 Θ(n⁴) 表在 n=500、每项 4 字节时也约 250 GB。

**3. 运输矩阵的分数解。** Cuturi，[Sinkhorn Distances: Lightspeed Computation of Optimal Transportation Distances](https://arxiv.org/abs/1306.0895)，§4 算法 1。给定两边边际，熵正则运输对指数核交替缩放。稠密每轮 O(n²) 时空，迭代数依容差。适用于能实现边际的支撑，禁边、极小温度或断开分量会导致缩放不稳定。可用来发现多个低代价空位，随后做整数匹配与原式复算。V11 的残余流已采用类似信息，单独重复调温价值有限。

**4. 指派灵敏度。** Volgenant，[An addendum on sensitivity analysis of the optimal assignment](https://dare.uva.nl/id/c2a123c1-4dd8-4853-bc6f-bc6ad31f2cfc)，摘要给出了最短路路线及总复杂度与求最优解同阶的结论。下述是本题推导。已知最优匹配与可行对偶，强制非匹配格后沿交替环补回缺口，代价等于该格约化损失加从占有者返回本行的最短路。稠密单源 O(n²)，全源 O(n³) 时间、O(n²) 空间。强制多格后的损失一般不能逐格求和，必须处理交替路径冲突。V12 已实测逐前缀继承的局限。

**5. 动态指派的热启动。** Dinitz 等，[Faster Matchings via Learned Duals](https://arxiv.org/abs/2107.09770)，定理 7、13，算法 2。先将整数预测对偶修回可行域，再以紧边构造最大匹配、更新价格。论文中第一步 O(m+n)，第二步有依赖最优价格距离的界和忽略对数因子的 O(mn) 退路，m 为边数。可把上轮独立集或残余问题的价格拿来初始化，对新增边重新验算对偶，避免每步重训。若改变了许多成本且紧边几乎全失效，热启动没有速度保证，低精度浮点也不可直接充当整数证明。

**6. 资源约束最短路与定价。** Mandal、Regan、Yarkony，[Local Area Routes for Vehicle Routing Problems](https://arxiv.org/abs/2207.04520)，§§2.1、3–4。局部集内的初等路径预先求解，外层以部分记忆允许非局部回访，按重复路径增加记忆，结合列生成。适合有稀疏邻域和可组合资源的路径。本题可按窗口重叠及低约化损失选择邻域，冲突见证决定哪些任务须保留到下一层。固定入口和 k 个可选点的标量子集 DP 为 O(k² 2^k) 时间、O(k 2^k) 空间，资源标签及动态扩充可能导致全局指数增长。这里不同序列的账单、风险和收益需一起传递，不能直接重用单个最短片段。

**7. 列生成的对偶稳定化。** Haghani、Contardo、Yarkony，[Relaxed Dual Optimal Inequalities for Relaxed Columns: with Application to Vehicle Routing](https://arxiv.org/abs/2004.05499)，§§2.2–2.5。相似任务替换损失能约束价格差，无法证明的价格约束要在终止时移除活动项并重新定价。适合覆盖主问题和可以估计替换代价的列。对本题，同窗口、同前驱、相近费率的任务可用于生成或初始化价格，但须计入两端相邻奖励和账单变化。全对候选 O(n²)，每轮另付主问题和定价代价，最坏列数指数。若主问题仅含已采样路线，求得的对偶通常还不能为全空间发证。

**8. 拉格朗日乘子初始化。** Parjadis 等，[Learning Lagrangian Multipliers for the Travelling Salesman Problem](https://arxiv.org/abs/2312.14836)，Held–Karp relaxation 一节、算法 1。利用预测乘子改善 1-tree 的初始松弛质量，再用松弛解的度数偏差调整乘子。原文针对无向 TSP；稠密最小生成树每轮 O(n²)，训练成本另算。本题可改为以弧和位置的占位差为次梯度，两个精确稠密匹配每轮 O(n³)，沿父子状态热启动。只在两侧相消或已计入常数时有有效对偶界。开路端点、有向性及顺序费用阻止直接套用原文 1-tree。

**9. 非线性目标和线性替代。** Ferber 等，[SurCo: Learning Linear Surrogates for Combinatorial Nonlinear Optimization Problems](https://arxiv.org/abs/2210.12547)，§§3–4 和附录算法 1–4。对可微代价通过组合求解器学习更丰富的逐变量权重。适合有重复求解预算的分布或单例；每轮至少一次组合求解和梯度计算。本题若把替代求解器限制为 k×k 指派，普通稠密实现 T 轮仅求解部分为 O(Tk³)。逐格权重可打破一条全局切线的限制，但实际分数必须复算，且学习代理无全局最优保证。V11 四任务反例只排除了某个一维权重族的完备性。

## 建议

从可行排列中抽取彼此不可达、彼此不相邻的任务，冻结其他任务后，用位置指派重排空位。窗口与所有固定前驱变成单格约束，所有相邻边的贡献完全可分。等费时对每个切点可在这一受限空间精确求解一次指派。非等费时，移动任务间仍有顺序相关的二次项，须取界或复核真实账单。该做法能保证弧与位置来自同一条路线，并允许同时发生多个不相交的循环。是否值得替换现有方法取决于等时对照。

## 补录前驱定价

**10. 参数割求偏序回归。** Won 与 Jung，[On the Correctness of the Generalized Isotonic Recursive Partitioning Algorithm](https://arxiv.org/abs/2401.04847)，定理 1–3 与引言。令一组节点先拟合同一常数，以最优上集和下集分开这组节点，分治保留最优性。本文处理可分凸损失。这里仅用带正权平方损失，在当前组总费率 f 与总质量 d 下，按权 d fᵢ−f dᵢ 求前驱闭包，正负收益接源汇，前驱约束用大容量。文中综述一般偏序的既有 O(n⁴) 算法。本轮实现复用 Dinic，至多 2n−1 个网络，直接上界 O(n³(n+m))，不套用更快文献界。技术难点在于如何把流守恒式变成严格账单，分开根价格与删除前缀后的价格。实现见 tight/cut/model.hpp。

**11. 按层次输出可用拟合。** Luss、Rosset 与 Shahar，[Efficient regularized isotonic regression with application to gene–gene interaction search](https://arxiv.org/abs/1102.5496)，§§2–3。由整组常数出发，每次用最好二割改进一个组。任一阶段的正则化拟合可以提前使用，适合有明确偏序、需多种复杂度预测的场景。本文只借用递归的划分结构。每轮含一次有序集切割，若用这里的 Dinic 代价，则同上。应用时必须区分拟合密度与实际收费，尤其是提前截断或整数化后，不能再假定拟合是精确最优。只要在原前驱边上保留非负流，后续账单等式与下界仍成立。
