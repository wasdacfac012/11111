# 链对 min-cost projection、Sidney 分解、局部一致性：补充文献与严格成立条件
2026-12-20。Agent 2 补充静态研究；在正式盲测期间未改原型、未运行新实验。本报告提出尚未实现的理论方向，不报告虚构得分或性能。

## 1. 源码重合复核

重新阅读附件 `old/Astra_V11.cpp` 第三分支的如下代码：

- 2423 行 `Options.assignment=0,symmetric=.50f,sink=.55f`；默认不启用该可选指派模块。
- 2528 行起 `Potential`，2625 附近 `Potential::cost(a,b)`：在每对链上倒序做跨链最小费用 DP（`out[x]*pending[y]`、`prior(x,y)`），把最优费用并入 `fixed`，转移的额外费用存为 `tau[x][y]`；后续 `project()` 用 `tau` 计算带收益价格的投影。**链对预算DP不是 V12 首创。**
- 2899 行起 `Assignment::energy`：正向 DP，使用逆向 regret 与正向势差的加权组合、非负截取；`bridge` 对两相邻任务的各第三链进度取共同可用的区间，并计入半数对称 regret；`prices` 解弧价，`install` 把价格/新 regret 混入构造。这与 V12 共享第三链的弧 regret 原理直接重合。
- 旧 `Potential::transfer`、`adjust` 使用压缩进度组、价格与矩调整，说明对局部一致性的软定价也不是新发明。V12 真正独立的内容是整数安全核、投影必要位置窗、条件前缀精确更新、三链非重复计费、秩下凸包、穷举核验及独立实现。勿仅改名称重复旧方案。

对 `chain_pair_theory.md` 和 `chain_pair_budget.hpp`、`chain_triple_budget.hpp` 的静态复核：主定理成立。若全局窗为闭区间，两个不同任务且 Hi[i]<=Lo[j] 则强制 i<j（相同位置不可能）。每级 DP 需要转移合法性，不可只检验两个端点有限。实际前缀必须本身是合法前缀；单独调用 `Prefix::delta/take` 并不自动证明所有前驱/窗合法，调用者必须先执行几何检查。不能把 DP 有限误解为存在全局合法补全。

三链窗投影比链对窗更窄，故三链最优值不小于三个链对值之和：设任务在三链投影位置 t3，在其中两链位置 t2，则 t3-t2 ∈ [0,l_excluded]，三链必要窗的可能真实位置区间 [t3,t3+n-l_triangle] 包含于两链对应区间 [t2,t2+n-l_pair]。两链强制前驱也都在三链内保留。真实前缀后同理，三链和两链从同一真实进度开始。若独立三链投影表因矛盾为 INF，可仅用于证明对应几何补全不存在，不应用 INF 参与普通相减。

对任意三链簇 T，令 `c_T=D_T-Σ_{e⊂T}D_e≥0`。任意非负 α_T 若 Σ_{T⊃e}α_T≤1，则
`LB=C_fixed+Σ_e D_e+Σ_T α_T c_T≤C_true`。
证明：每个实际跨链收费 C_e≥D_e；每个 T 的真实局部多链收费 Σ_e C_e≥D_T，故 c_T≤Σ_e(C_e-D_e)。用覆盖条件合计，不会重复索取同一残差。此结论可做三链分数打包 LP（k≤32 时变量至多 4960，边约束 496），但不保证提分；仍是账单下界。根最优覆盖也不必是各 prefix 最优覆盖。

## 2. Sidney/Lawler 理论，严格等价及适用范围

任务 i 生成量 o_i≥0、单位输入价 p_i≥0。路线 P 的顺序收费是
`C(P)=C0+Σ_{i≺j} o_i p_j`。
由给任务 i 指派处理时长 d_i=o_i、权 w_i=p_i，定义完成时间 T_i=Σ_{j≼i}d_j，则
`C(P) = C0 - Σ_i p_i o_i + Σ_i w_i T_i`。
所以 **忽略相邻收益/风险与位置窗，只最小化账单** 等价单机非抢占、带任意前驱的加权完成时间问题 1|prec|Σw_i T_i。位置窗是任务在排列中的索引约束，既不等价实时间释放期，也不等价实时间 deadline；无窗定理不能直接应用原问题。忽略窗所得纯账单最优值仍是原账单下界。

### 2.1 已联网核验的原始研究和现代相关文献

以下均为真实检索所得；出版社摘要或公开论文节选可核实的结论，不声称逐页通读全部文献。

1. **Sidney, J.B. (1975)**, *Decomposition Algorithms for Single-Machine Sequencing with Precedence Relations and Deferral Costs*, Operations Research 23(2), 283–298. DOI [10.1287/opre.23.2.283](https://doi.org/10.1287/opre.23.2.283)；[索引/摘要](https://ideas.repec.org/a/inm/oropre/v23y1975i2p283-298.html)。核心：对前驱封闭的非空初始集合 I 求最大密度 ρ(I)=w(I)/d(I)，存在一个最优顺序遵循相应初始块分解。递归剥离可有效缩小纯费用搜索，但不可再分解的 stiff 块仍可任意大，不能随便给其内拓扑序。密度集合问题可由参数最大闭合/最小割解；这不是对一般带前驱调度 NP 难性的一次解除。迁移：费用保底路线、块启发式、当分解足够细时精确纯费用；收益、风险和窗必须另行处理。
2. **Lawler, E.L. (1978)**, *Sequencing Jobs to Minimize Total Weighted Completion Time Subject to Precedence Constraints*, Annals of Discrete Mathematics 2, 75–90. [出版社及 DOI](https://doi.org/10.1016/S0167-5060(08)70323-6)，[公开技术报告](https://ir.cwi.nl/pub/9714/9714D.pdf)。作者明确给出：一般前驱为 NP-complete；series-parallel 偏序上的纯加权完成费用可在 O(n log n) 求解，并给出多项式 Sidney 分解过程。该复杂度是论文相应结构输入上的优化过程，并不意味着从任意稠密前驱图发现/验证偏序分解也只需 O(n log n)。迁移：识别真正的串并偏序、对无窗费用求精确下界，作为构造保底；非串并部分照样难，且不能扔掉高分路线只保留最小费路线。
3. **Correa, J.R. & Schulz, A.S. (2005)**, *Single-Machine Scheduling with Precedence Constraints*, Mathematics of Operations Research 30(4), 1005–1021. [公开论文](https://web.mit.edu/schulz/www/epapers/cs-mor-2005.pdf)。研究加权完成时间的 LP、Sidney 分解及相关近似；第3.3节在串并偏序上相应 LP 存在整数最优解。这里串并指递归构成的偏序：并联是不相交偏序并、模块间不可比；串联是 A 的每一元素都先于 B 的每一元素，**不是**忽略方向后的 precedence graph 恰好是通常图论意义的 series-parallel graph。迁移需要先判定/构建这种偏序层级；可考虑稠密可比关系图与不可比关系图的组件递归分解，节点有限即可验证。没有证明加上 rank windows、预算与 score 后 LP 仍整数。
4. **Schulz, A.S. & Uhan, N.A. (2011)**, *Near-Optimal Solutions for Almost All Instances of Precedence-Constrained Scheduling*, Mathematics of Operations Research 36(1), 14–23. [作者公开论文](https://web.mit.edu/schulz/www/epapers/su-mor-2011.pdf)。第2节起以 initial set、最大密度、stiff 实例刻画 Sidney 结构；文中涉及几乎所有实例的近优性质及多项式分解。该概率陈述对应其随机模型，不等于本题生成器/官方实例。可借鉴分解对不同稠密度前驱的影响，但没有已验证的分数增益模型。
5. **Chekuri, C. & Motwani, R. (1999)**, *Precedence constrained scheduling to minimize sum of weighted completion times on a single machine*, Discrete Applied Mathematics. [DOI](https://doi.org/10.1016/S0166-218X(98)00143-7)。一般前驱下的组合 2-近似与排序 LP 的近似关系。用途是较快纯费用近似方案，并非预算可行保证；固定账单 C0 与自身项平移后也不应无条件将比率解释为真实收费或 score 的 2-近似。
6. **Jäger, S. & Warode, P. (2024, SOSA)**, *Simple Approximation Algorithms for Minimizing the Total Weighted Completion Time of Precedence-Constrained Jobs*. [DOI](https://doi.org/10.1137/1.9781611977936.8)，[arXiv](https://arxiv.org/abs/2309.12031)。现代、较简单的加权轮转等近似思路；面对一般前驱的单机问题仍是近似，不是多项式精确法。可供保底种子；在已有成熟多起点构造面前，不能期待仅替换费用种子就带来质变。

参数最小割的基本迁移推导（独立推导）：对候选密度 λ，最大化 Σ_{i∈I}(w_i−λd_i)，约束 I 前驱封闭，可令正利润节点连源、负利润节点连汇，未选前驱的边容量设为大于总有限容量的 M（i→其每个前驱）。最小割源侧是最大闭合集。在所有 d_i>0、非空 I 的情形，存在密度>λ的 I 当且仅当最大闭合利润>0。这可二分、利用有理精确比较或参数流；每次检验多项式，但精确密度算法要控制分母和复杂度，不能将扫描实数视为精确有限算法。

若允许 o_i=0，避免直接以 w_i/o_i 作除法。一个严格整数化办法：令 M=nΣ_i p_i+1，令 d'_i=M o_i+1。对任意两个排列，附加每任务的 1 所导致的加权总完成时间差绝对值小于 M；故原整数费用较优的排列在变换后仍严格较优。可在纯费用算法中采用正处理时长 d' 并比较交叉积，最后按原账单验收。不能因此在原收益目标中硬固定零时长任务必须最先。

### 2.2 新定理：独立链、全窗的 min-cost pair projection 恰好精确

**条件必须同时满足**：
- 前驱偏序由不相交链组成，链间无额外强制顺序；
- 所有任务的索引位置无额外限制（或剩余子问题仍满足此性质）；
- 优化的是顺序账单，不附带相邻收益/风险；
- 可先做上段零处理时长扰动，或另行处理零时长密度并列。

在一条链中，对其剩余任务取最大密度的非空前缀作为一个块，删除并递归；密度非增。否则后一块密度更高，则两块组合会有更高平均密度，与前块最大性矛盾。用统一确定的 tie-break 将所有链块按密度降序合并，链内顺序保持。其最优性可直接由 Sidney 分解证明：任意初始集合由各链的前缀并组成，其密度是所选前缀密度的时长加权平均，故至多为各链最大前缀密度的最大值；选达到该值的单链块是合法的最大密度初始集，块内顺序已由该链固定，递归可得全局最优费用。

所得全序删除其它链后，对任意两个链仍然是按相同块密度合并，故还是该两链的纯费用最优序。因此所有链对 D_ab[0,0] 可以被**同一个排列**同时实现，跨链费用和与同链费用合计就是全局最小账单。进一步，任意三链簇的三链 D_abc 也恰等于 D_ab+D_ac+D_bc；三角纠正必为零。对任意已经固定的合法真实前缀，若剩余链无额外跨链约束/位置窗，同理。该证明给出适用条件下的精确性，不外推一般串并偏序、跨链前驱或 rank windows。实现可从链的累计时长/权重做最大密度前缀（朴素 O(n²)，凸包可避免重复遍历）及堆归并 O(n log k)；只求纯费用路径廉价。实际高分路径可能有极大额外费用换取收益；最小费用证书≠原问题最优。

## 3. 从局部方向到全局排列：线性排序与真正的局部一致性

**Grötschel, M., Jünger, M., Reinelt, G. (1985)**, *Facets of the Linear Ordering Polytope*, Mathematical Programming 33, 43–60. [DOI](https://doi.org/10.1007/BF01582010)，[公开论文](https://www.zib.de/userpage/groetschel/pubnew/paper/groetscheljuengerreinelt1985c.pdf)。赋每对任务一个方向变量 z_ij=1 表示 i 在 j 前。完整排列恰为传递 tournament：z_ij+z_ji=1，并禁止每个有向三环，即 z_ij+z_jk+z_ki≤2（两种方向）。证明：一个最短有向环若长度>3，由首项与第三项之间的 chord 可找到更短的有向环；故无三环即无有向环，且 tournament 的拓扑序唯一。论文讨论 3-cycle、fence、Möbius ladder 等面；仅三角约束的 LP 并不能刻画一般 n 的线性排序凸包。

应用到链对 DP：
- 每个链对的 DP 路线固定该两链的全部跨链比较；同链比较预定。
- 若对于所有分别来自三条链的任务三元组，方向没有三环，则拼接得到唯一全序。来自至多两条链的三元组已由局部 DP 路径保证不成环。
- 该全序仍可能违反全局位置窗。局部投影 rank window 仅必要条件；必须检查真实 rank 或增加相应全局一致性。未校验前不能输出该路线。
- 对三链做独立 DP 仅确保该簇内部一致，不保证它选择的链对投影与其他重叠簇一致。即使边不交三链覆盖，也只代表安全账单下界。
- 连续 LP 中 z 可能分数，三角约束不等同于全局可行排列。若 LP 解确为二元且满足全部三角、前驱、真实位置和账单，则其纯账单顺序可行；完整 score 仍需以真实相邻弧计算。普通 dense 三角检查 O(n³)、空间 O(n²)，可尝试只对观察到的冲突生成切平面。

### 3.1 现代 cluster pursuit 和 min-marginal 价格

**Sontag, D., Meltzer, T., Globerson, A., Jaakkola, T., Weiss, Y. (2008)**, *Tightening LP relaxations for MAP using message passing*, UAI 2008, 503–510. [论文/摘要](https://proceedings.mlr.press/r6/sontag08a.html)。从低阶 LP dual 出发，逐步增加能改善松弛的高阶一致性簇，沿用已有 dual；簇增大时子问题成本指数增长，故应按冲突选择。这里 MAP 常为 max dual 上界；本题账单是 min 的 dual 下界，方向必须反过来。迁移：把链对/三链路径当结构因子，对其跨链方向/进度的共同观测进行双边价格抵消；不必枚举完整指数路径，但 DP 代价会随簇维数乘增。它不是 Sinkhorn 或原 V11 任意软价格微调。

**Sontag, Globerson, Jaakkola (2008)**, *Clusters and Coarse Partitions in LP Relaxations*, NeurIPS 21. [公开论文](https://proceedings.neurips.cc/paper/2008/hash/a1140a3d0df1c81e24ae954d935e8926-Abstract.html)。通过域的粗划分控制高阶一致性成本，约束更小的投影变量而非完整状态。迁移：对进度计数的一些区间、跨链相对方向或累计输出桶只同步必要特征以控制内存。这与旧 V11 的桶思路存在关联，单纯重新分桶并非创新；重要不同是维持严格全局账单分解、双边价格相消。复杂度依簇/桶划分，仍无完整精确保证。

**Sontag, Choe, Li (2012)**, *Efficiently Searching for Frustrated Cycles in MAP Inference*, UAI 2012, 794–803. [公开论文/摘要](https://proceedings.mlr.press/r10/sontag12a.html)，[arXiv](https://arxiv.org/abs/1210.4902)。在其 pairwise graphical model 设置中，可近线性搜索最受挫的一般长度环，迭代添加循环一致性约束。迁移：以独立链对最优投影中的确定方向冲突定位三链簇，再用以下强制方向费用作为可靠度，而不是遍历所有三链簇或按 c_T 静态贪心；但该论文的近线性复杂度**不能**直接转移到密集 rank-dependent 链路径问题。

## 4. 新算法原语：O(n²) 同时提取所有链对方向的精确机会成本

这与只求一个 DP 最优值或在具体 (u,v) 的局部转移 regret 区分。令链 A 长 a，B 长 b，F[u,v] 为从起点到 (u,v) 的最小已确定跨链收费，D[u,v] 为后缀最小费用；两者均使用同一 DP 合法转移，F 起点、D 终点皆为 0。令 i=A[u]，其选取弧费用 `c_i(u,v)=o_i P_B[v]`（或含加价的同一转移费用）。定义
`M_i(v)=F[u,v]+c_i(u,v)+D[u+1,v]`
，不可达或不合法转移给 INF。

**定理**：设 j=B[w]（0-based）。强制 i 在 j 之前的该链对最小费用为
`A_ij=min_{v≤w} M_i(v)`；
强制 j 在 i 之前的最小费用为
`A_ji=min_{v≥w+1} M_i(v)`。
证明：每条合法链对路径恰通过一次选 i 的弧，此时已经选择的 B 前缀长度 v，因而 i 在 j 之前当且仅当 v≤w。固定 v 后最优起点至弧和弧后至终点路线可直接拼合，因为位置及累积费用状态仅依赖 (u,v)，转移合法性完全在该 DP 上定义。故各 v 条件最优值即 M_i(v)，取相应区间最小。

每个 A 的 i 扫描 v 一次构造 M，再扫前、后缀最小，立刻给出所有 j 的两个方向最优值。总 O((a+1)(b+1)) 预处理与空间。所有链对总 O(n²)，减去 D[0,0] 即强制方向机会成本。真实前缀下从该对当前进度启动 F、固定 suffix；不能沿用根前向 F 冒充严格条件值。加价允许有负数，因为 DP 是 DAG 最短路；INF 需独立标记，避免溢出。

这给两个具体用途：
1. **合法精确方向分叉**：某链对若独立最优方向与另一簇冲突，二元分支 i≺j / j≺i 可直接用机会成本建立费用下界；若某分支已经超过预算就剪枝。方向约束加入后按链对 DP 局部更新，但可能改变链覆盖/更多投影的可行性，因此全局精确搜索仍指数。
2. **诊断局部一致性**：先选每个链对最优路线，并检查三环/全局 rank；依据强制方向的最优损失识别重要冲突，不要根据任意 jitter 或束宽估计其真实代价。

对三链簇，F/D 是三维进度。计算其投影某对方向的 min-marginal，可对每个 i、对应另一链进度 v，把第三维合法转移的 F+c+D 最小化，再同样做前后缀最小。一次扫描三维状态图 O(product(lane sizes+1))，一次存各对所有方向 O(Σ l_a l_b)。若所有簇全读/存，最坏 O(n³) 状态数量与较大常数；建议仅为冲突选取少量簇并重用表。三维 DP 的强制方向机会成本只是该簇的精确机会成本，不是原路线的真实全局机会成本。

## 5. 尚未实验的新耦合方向：全局 rank 方程和重叠簇双边 dual

### 5.1 从每个链对路径直接耦合全部任务 rank（不同于单弧 hull）

对 i∈链 a，k_a(i) 为 i 在自身链下标；令 v_b(i) 是链对 ab 中在 i 前面的链 b 任务数。任意真实全序满足

`r_i = k_a(i) + Σ_{b≠a} v_b(i)`，
`L_i≤r_i≤H_i`。

对 min bill，取非负 α_i,β_i，把满足 rank 窗的真排列上非正的两项加到账单，即
`LB(α,β)=C0+within+Σ_i[α_i(L_i-k_a(i))+β_i(k_a(i)-H_i)] + Σ_{a<b} min_{path_ab} [f_ab(path)+Σ_{i∈a}(β_i-α_i)v_b(i)+Σ_{j∈b}(β_j-α_j)v_a(j)]`。

对任一真实排列，该路径组可行，且所有 rank 违约加价非正，所以这是严格 min-cost 下界。每次评估仍 O(n²)，仅在选 i 的转移增加 (β_i−α_i) * 当前另一链进度。固定真实前缀后应扣除固定贡献/或把已定 rank 部分单独核算。若某路径组独立最优，计算 r_i 后的 rank 窗违反量是价格双目标的次/超梯度方向（最大化 concave lower bound）；可做投影次梯度、bundle 或确切坐标更新，任何一次任意非负价格本身有效，但普通次梯度迭代下界不保证单调。使用整数价格或有明确的向下舍入规则，不用浮点近似超过严格界。

该机制与 `chain_regret_rank.md` 已完成的单物理弧/单任务 slot 下凸包是不同层级：本式让**同一个链对投影路径**为每个任务的 rank 同时提供计数，而不是每条物理弧分别选择局部最优各链进度。在全局双指派中，rank 槽分配 y_it 也可直接用可消元的相等式 `Σ_t t y_it = k_a(i)+Σ_b v_b(i)`，给任意有符号乘子 μ_i；槽指派加入 μ_i*t，链对加入 −μ_i*v，常数项 −μ_i*k_a(i)，任何真实排列相消。不允许将已计入完整账单的 Smith 表达和新的链对完整账单重复相加，需拆权或取相应界。更强的桶/分布一致性尚待设计和验证。

### 5.2 重叠三链簇：不重复计费的方向 min-marginal 双边传递

以 e 表示链对。将每个真实局部费用 f_e 拆为基础因子和若干包含 e 的簇份额；所有份额系数非负且和为 1。也可以把完整账单全放在基础 pair DP，添加零目标三链因素，再靠价格传播（此次未实验）。对每个共享的方向变量 z_ij∈{0,1}（i,j 分属 e 的两链）在 pair 因子 A 与 triangle 因子 B 加上 +θ z_ij 和 −θ z_ij。任何真实排列诱导的各投影 z 相同，价格严格抵消。于是所有局部因子独立最小值之和是全局真实账单下界，允许任意多重叠簇；无需边不交，但必须维持价格/份额总账。三链子问题可在选择某较早任务时结算该方向费用。例如 z_ij=1 表示 i 先于 j，则选 i 的弧若 j 尚在另一链后缀内则加 θ；若方向很多，预计算价格后缀和，转移仍 O(簇维数)。固定前缀需继承并正确累计已决定方向。

单个二元共享变量的 **精确坐标更新**：当前其他价格固定，分别算因子 A 的 min-marginals a0,a1 与 B 的 b0,b1，追加 +θ z 和 −θ z 后对应两因子下界和
`g(θ)=min(a0,a1+θ)+min(b0,b1−θ)`。
其最大值恰为 `min(a0+b0,a1+b1)`。一组最优 θ 位于两断点 a0−a1 与 b1−b0 之间（不论先后）；中点 θ=((b1−b0)−(a1−a0))/2 也最优。证明：两点间选择同一个 z 的两分项并相抵；区间外某项分别线性下降。若两因子原最优方向严格冲突，局部下界增益为 min(|a1−a0|,|b1−b0|)，否则已可同向共享，增益为0。有限整数 min-marginal 时可直接选任一整数断点，不需浮点舍入。INF 情形：若某方向不可行，应作为该局部路径禁用处理；若另一因子也反向不可行，则该共有约束下无真实投影；不能直接用 INF 算 θ。此更新每次不降低当前 dual 值，但所有坐标轮转不保证 LP 全局最优，更不保证原整数最优。

概念伪代码：

    factors = pair_DPs_with_true_pair_bill
    optional triangle_factors = empty
    repeat until small deterministic work limit:
        solve factors exactly (DP); decode each pair direction
        diagnostics = local directional cycle / mismatch of rank
        select worst conflicting small cluster with actual opportunity costs
        add cluster if warranted (zero bill + balanced shared variables)
        for selected shared_direction z:
            compute min_marginals of its two incident factors via F/D scan
            choose exact breakpoint theta
            transfer theta; re-solve affected factors
        optionally update nonnegative rank-window prices
        keep max verified integer lower bound seen
        if all pair directions globally consistent:
            decode unique permutation; check hard windows, budget, and actual score
            this is only a candidate (unless entire objective proven)
        else use regret-weighted conflict/precision decisions in branch-and-bound,
             or perform bounded hard-consistent construction

必须注意：一次坐标方向传价会使相关因子的其他 min-marginals 失效，需要重新 DP 或动态更新；不能用一批旧 min-marginals 宣称每步增益严格相加。方向价格反复更新可能消耗竞赛时钟；单个选定三链 DP 的时间与空间 O((l_a+1)(l_b+1)(l_c+1))，总体最坏要乘坐标更新次数，且费用最优方向本身不一定利于相邻收益。更加昂贵的完整 pair path 一致性可能需要指数级路径域，不建议直接枚举。单个价格可精确算机会成本不意味着完整全序搜索多项式。

## 6. 下一阶段建议与失败条件

先离线、小规模验证上述两个新机制的严格性（全排列、每个新界≤真实最优费；所有强制方向 min-marginal 与逐条件穷举一致）。检查开发难例上三链冲突与全局 rank 窗违反率、实际费界提升、完整价调整耗时；与目前根 edge-disjoint triangle correction 对照。只有若明显收紧或形成真实可行投影，才考虑参与搜索。独立链全窗例定理预言没有三链纠偏收益，应作为反向检查，而非专门优化某个样例。

主瓶颈可能仍是相邻收益/风险和全局非线性目标，费用投影精确也不解决该瓶颈；旧软 Gibbs / 熵正则已失败，故不建议把上述算法简化为又一套调温度/改权重。更重要的是将“同一个方向决策”同时绑定邻接弧、slot rank 和费用投影，严格使用约化价和机会成本，或用真实高质量排列作 incumbent 开展有限的全局方向分叉。原始 score 的真实合法验收必须保留，不能根据 dual bound 直接估计提分。本文件没有新原型和新盲测数据；仅提供文献、数学核查与下一阶段方案。
