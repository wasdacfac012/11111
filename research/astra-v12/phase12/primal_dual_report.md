# Astra V12 双指派原始解构造研究（Agent 4）

## 结论先行

本阶段没有发现可以替代既有高分求解器的直接双指派构造法。根松弛上界有信息，但绝不能把它等同于好的 primal 构造。单次精确后继损失、有限两步预见、秩同步价格、累计量与秩的联合价格、按已访集合收紧全部残余累计区间、完整解 rollout 策略改进均已有独立 C++17 原型与开发验证。最亮眼的数学结果是：

- **秩同步和秩×累计联合松弛**可在两个指派框架内严格实现，无需枚举每一种完整排列。
- **条件累计区间重建**可在多个任务已经固定时，用真实累计量和剩余集合重算所有残余弧与位置权，而不是只给下一条弧重价。
- 在 112 个独立小题、预算乘子 1 和 14、随机双侧价格下，rank-only、rank×mass、以及 rank×mass 加每个合法前缀全矩阵重建，分别完成 224 次 runs，无任何整数线性界或账单下界误删。
- 直接构造实际分数明显落后于已有基线；热启动的完整解 rollout 共 8,852 个候选，在 12 道开发题上零改进。不推荐把任何这几种纯构造替换到正式竞赛版。
- 严格区分启发式构造与精确上界证书；本原型的队列截断、每父仅前三个替代分支、top-3 两步预见等均不具有全局完备性。

## 1. 文件和构建

依赖保留用户原始文件 `old/AstraJoint.cpp`，用预处理重命名其 main 后 include，原文件及 main_908 未修改。

```bash
g++ -O3 -std=c++17 -march=native phase12/AstraPrimal.cpp -o primal
g++ -O3 -std=c++17 -march=native phase12/AstraRoll.cpp -o roll
g++ -O3 -std=c++17 phase12/AstraRank_check.cpp -o rankcheck
./primal auto 3.98 15076213 4 < instance.in
./roll auto 1.95 15076213 same_instance_seed.out 0 < instance.in
./rankcheck 14000000 517 1 1 < small.in
```

- `primal_model.hpp`：旧 Cost/Bound/Smooth 与新增量指派的桥接；真实弧/位置权、pairwise-min 账单状态、双向 Hall 临界窗。
- `incremental_assignment.hpp`：Agent 3 负责的精确强制指派更新，供多原型共用。
- `rank_primal_model.hpp`：秩同步模型、rank×mass 顺序训练。
- `conditional_model.hpp`：条件累计区间、重建残余权矩阵。
- `AstraPrimal.cpp`：从空前缀直接构造，模式1仅 scaffold，2仅根约化价，3不训练桶价，0单步 mass，4两步 mass，5/6秩单/两步，7/8混合单/两步，9/10条件区间重建 mass/rank。
- `AstraRoll.cpp`：可从当前实例即时产生的合法 warm seed 做政策 rollout；会保留不差于 seed 的合法结果，未获得 positive evidence。单独研究程序，不把历史答案文件嵌入输入。
- `AstraRank_check.cpp`：n≤10 全排列整数核验，包括随机价格、增量 force、可选全前缀重建。
- `primal_development.csv`：5 种构造各 8 道开发题逐题独立评分。
- `rank_checks/`：三个安全性实验的原始记录；`primal_*_dev/` 和 `roll_warm_dev/`：输出与日志。

本轮后续代码另接入主智能体的 chain-pair 费用界（最多32条链时启用），表中早期 8 题构造诊断发生在接入前。注意不要把这两种版本的结果混淆。

## 2. 模型

沿用 V11 记号。任务输出量 o_i、输入单价 p_i、基础质量 Q、相邻收益 G 和风险 R（均按1000整数化），固定账单 C0，预算 B。排列 P 的账单与得分：

\[
C(P)=C_0+\sum_{a<b}o_{P_a}p_{P_b},\quad
S(P)=\frac{100(Q+G(P))}{Q+100000(n-1)}\exp(-C/B-R/500000).
\]

设切点 H>0，预算乘子 η≥1。任一预算可行 P：

\[
\log\frac{S(P)[Q+100000(n-1)]}{100H}
\le (Q-H)/H+G/H-R/500000-\eta C/B+\eta-1.
\]

使用 V11 Smith 累计费用恒等式，取正长度 d_i=o_i+α（若有零输出，用 α=1），q_i=p_i+β（原型 β=0），费率链的凸函数 F_i(s)。若在排列真实累计位置 s_i，则相邻（含虚点）满足：

\[
C=C'+\frac14\sum_{i\to j}[F_i(s_i)+F_j(s_i+d_i)]
-\sum_i t_i(\alpha p_i-\beta o_i).
\]

根松弛的两个最大权指派：相邻弧一进一出 A（允许不相连的多个环，含虚点），任务-实际位置一一匹配 D。价格只是对共同事件的拉格朗日耦合。任意真实排列构成两份合法指派，其模型中重复价格完全抵消；前驱乘子 λ≥0 加入 λ(t_j-t_i-1) 仅增加上界。浮点仅用来训练价格；精确发证用旧 V11 向外舍入、整数 Hungarian 与 exact::ub。

### 定理1：秩同步双指派的有效性

设固定秩分桶 b(t)=floor(t/h)，每任务每桶引入出价 u_i(b) 和入价 v_i(b)。真实弧 i→j 的位置满足 t_j=t_i+1。对可用的相邻位置 t，先求累计起点可行区间

\[
I_{ij,t}=[\max(\ell_{i,t},\ell_{j,t+1}-d_i),\min(h_{i,t},h_{j,t+1}-d_i)].
\]

其中 l/h 为原 V11 根累计范围。每个连续的秩桶对 (b(t),b(t+1)) 仅取这些区间的凸包 J；这可能放宽中间的洞，但不删真实点。对该模式取弧收益风险减凸费用的最大值，加 u_i(b(t))+v_j(b(t+1))，对所有模式取最大形成 A_ij。槽位 D_it 用实际秩 t 抵扣 u_i(b(t))+v_i(b(t))，并包含真实位置修正与前驱仿射项。

证明：任一真实 P 中，真实 (t_i,s_i) 落进对应弧桶模式的累计凸包。该模式最大值不低于真实弧贡献；位置项中的出入价精确抵消两相邻弧的价，虚点价零，前驱项非负。两指派最大值各自不低于 P 对应匹配和。加 V11 常数后给出严格同向上界。由于 F_i+F_j 仍凸，固定模式内的整数最小费用点为全区间极小点 m 截断到 J；多一次线性扫描实际相邻位置可构造所有秩模式，而非 O(n²) 个 (s,t) 对。每条实弧最多 2K-1 个秩模式。

这是 **rank-only**（模式5/6）；它用秩价代替累计桶价，但弧费用仍按累计量凸函数正确求界。

### 定理2：累计量与秩联合价格

对每个任务再保留原 V11 的累计桶出入价 a_i(k),c_i(k)。一个弧秩模式的累计凸包进一步与每个累计桶对 [k(s),k(s+d_i)] 的区间相交。每个非空交区间内，两组价格皆为常数，仍可通过凸最小值截断求模式值。D_it 先取允许累计桶中的最大值抵扣 a_i+c_i，再抵扣该固定秩桶的 u_i+v_i。

证明同定理1，真实弧的两组模式与真实槽位两组模式均一致，四个价格分别抵消。模型包含原 V11 mass-only（秩价全零）和 rank-only（mass价全零）的价族，理论上对全部价格做全局最小化时，最优联合上界不比两者弱。实际有限时间只用块坐标训练：先拟合 mass 价，冻结，再拟合 rank 价；因此 *实测联合界不承诺优于分别充分训练的界*。

实现对每条弧先缓存累计模式内的最优值。秩凸包查询只在边界被截断的最多两段重算费用，其余模式值可直接读取；避免完整 rank×mass 模式存储。根价格训练用原 Smooth L-BFGS 稀疏候选，但发证/构造矩阵使用全部根合法弧。

### 定理3：已访集合条件下更严格的累计始点范围

给定合法前缀 P、深度 t、已访集合 S、真实 padded 累计量 X_S=Σ_{i∈S}d_i。剩余任务集合 U。对每个 i∈U 的可能位置 r：

\[
L_i'=\max(L_i,t+|\mathrm{pred}(i)\cap U|),\quad
H_i'=\min(H_i,n-1-|\mathrm{succ}(i)\cap U|).
\]

在 i 之前的必选剩余任务集合 A 包含所有剩余祖先、及 H'_j≤r 的其他任务；在 i 之后的必选集合 B 包含剩余后继、及 L'_j≥r 的其他任务。若 A∩B 非空或数量不足，排除此位置。否则恰需从 U\(A∪B∪{i}) 选择 k=r-t-|A| 个。分别选择 k 个最小/最大的 padded 输出量，得到累计始点下/上界：

\[
\ell'_{i,r}=X_S+\sum_{j\in A}d_j+\sum_{k\text{ smallest free }}d_j,\quad
h'_{i,r}=X_S+\sum_{j\in A}d_j+\sum_{k\text{ largest free }}d_j.
\]

与根区间相交，两相邻弧再按定理1组合两任务区间。这是安全条件限制：任一真实后缀必有上述 A/B 次序，且自由选量落在排序极值之间。当前末项出发的累计量固定，所以其出弧用真实权；首个未排位置同样真实固定 X_S。

实现每次按剩余任务输出量排序，O(m³) 枚举任务-位置-剩余任务，构造新的残余 A、D 矩阵，随后重求两个 Hungarian。固定根价格，因为只改变剩余权而不改变已固定部分的价格，旧固定前缀之和仍可用。深度 n/4、n/2、3n/4 各允许一次条件重建（全搜索最多3次，矩阵共享控制内存）。

若重建无完美指派，合法后缀必不存在；程序的时间中止回退不作剪枝证明，旧矩阵仍可用。

## 3. 窗、预算、增量匹配与构造

### 3.1 Hall 窗口保底

对 [t,last] 中剩余任务，假设当前区间完美匹配可行。令 T 为最早使剩余任务中截止≤T 的数量恰等于 T-t+1 的位置。要取下一项 j，除 j 的 release≤t，还需 H_j≤T。删除第一个槽位后，Hall 违约的区间只能原先是包含 t 的饱和区间 [t,h]，且未删除其中的任务。故上述条件对剩余位置匹配的保持充要。反向定义最晚饱和 release 同理。

对于前驱传播得严格 L_u<L_v、H_u<H_v 的边 u≺v，若任一区间完美匹配发生 v 在 u 之前，则两者交换后窗仍合法（前驱放到较早槽位，后继放到较晚槽位）。交换严格减少以固定拓扑序名次计的逆序势，故存在拓扑合法的区间匹配。每次选择 j 仍要求其前驱均已访，此后可继续前述过程。从而 Hall 与前驱足以保证几何可完成性，但 **不代表预算可完成性**。

### 3.2 账单下界

对每个 unordered pair，先扣允许两个方向的较小账单，若前驱/不重叠窗强制方向则取该方向。PairBudget.lower 为所有已确定方向真实账单、未决对的最小值之和再加 C0。固定剩余左端 j 时增加

\[
D_j=\sum_{k\in U\setminus\{j\}}[o_jp_k-\min_{allowed}(o_jp_k,o_kp_j)].
\]

删 j 后 O(m) 更新各剩余两端损失，固定整条路径 O(n²)。所有 pair 方向决定后下界就是实际账单。若 next>B 安全排除。最终版本还接入另一个更强的链对投影费用界（k≤32时），单后继 O(k)。

但预算可行性最坏仍 NP-hard；无已知可行 seed 的纯 scaffold 可能无法找到预算合法解。因此程序保留所有已验证可行排列中的最好结果；若未找到可行解，返回非零而不输出伪合法排列。

### 3.3 单步条件损失

在已固定前缀节点，F 为已固定弧和任务槽的真实桶权之和。A*、D* 为两份残余最大权指派，原始线性上界 U=F+A*+D*。接 j 时强制 A(last,j)、D(j,t)。利用交替环最短路（Agent 3 证明）求强制损失 p_A,p_D：

\[
U_{child}=U-[p_A+p_D+(A_{last,j}-\bar A_{last,j})+(D_{j,t}-\bar D_{j,t})].
\]

实际权 bar 使用真实累计位置及模式价。求同一父节点所有后继只需 A 的一次 reverse shortest path、D 的一次 forward shortest path；选中一个任务后翻转最便宜交替环并删行列，O(n)额外匹配状态，精确保留剩余指派最优。

**注意当前末项单行重价的等价性。** 若仅把已知累计点下的当前出弧行重价并删不可用 j，再重优化 A，每个可用 j 的条件最优值仍等于旧 A*−p_A−(A−barA)；新 A* 只是对这些候选取 max。故这种单行修改本身不能改善候选之间的排序。真正更强是修改 *剩余全部弧* 的不可达累计区间，或对每个 j 联合考虑其下一步。

### 3.4 单端惰性分叉伪代码

```
read and validate problem
construct Hall-safe cost/arc scaffold candidates; strictly validate budget
choose H from best available valid witness
train root price vector; integer-verify full arc and slot matrices
make root residual assignments
while time remains:
  descend from root or lazily stored branch
  at each prefix:
    optionally rebuild conditioned remaining matrices at selected depths
    compute critical deadline, pairwise (and chain-pair) budget bounds
    run two shortest alternating-path trees
    enumerate legal next tasks and compute exact conditional losses
    sort by loss
    mode 4/6/8: try top 3 tasks and price the best complete second step
    enqueue a bounded number of alternatives with shared parent and trees
    commit selected task, flip both alternating rings, delete row/col
  independently validate every complete path; retain best actual score
output best valid path
```

Queue priority uses heuristic estimated remaining relaxation gap proportional to residual task count; it is *not* a rigorous upper bound. Queue truncation and top-3 choices deliberately forgo completeness. Complexity: frontiers of one parent O(m²), one path O(n³), top-K fixed lookahead O(Kn³). Active matrix storage O(n²) per shared weight set; active alternative state O(n) per state. Exact exhaustive traversal worst-case exponential. Root graph preparation O(n³), ordinary rank modes O(n³) across n² arcs, combined mode verification O(n³+n²KrKm) in a generic implementation (mode-cache reduces expensive function evaluations; K values bounded in the prototype). Three condition rebuilds O(n³) total with fixed configured bucket counts; if both Kr/Km scaled as n, generic combined modes can be higher. No NP-hard problem is claimed polynomial-time exactly solved.

### 3.5 完整解策略改进

AstraRoll 持有合法 seed，任意前缀的未排后缀就是当前完整合法见证。在选中深度用精确条件损失提出若干替代任务，对每个替代分支以 residual dual v/u 评估剩余 Hall-safe candidate，再加保留当前见证相邻弧的偏好，O(m²) 完成整条路线。只用真实非线性得分和账单判定是否接受；若未改进则沿原见证前进。由于见证永远保留，若 seed 存在，输出不会更差（除浮点比较低于1e-12的容差），不要求真实最优一定在线性支持点上。

这不是全局最优性定理。完成策略依然很弱；本轮实测没有改进暖启动。

## 4. 安全性核验

小规模输入来自 Agent 6 独立随机/压力集，不把 optima 用作 solver 输入。对 n≤10 的每个排列先严格验证窗/前驱/账单。对于预算可行路径：

- 用随机质量切点固定模型（本 checker 取 Q+85000(n−1)）和两种预算乘子 μ=1、14。
- 给每任务每桶随机正/负价；前驱乘子通过原平方参数得到非负。
- 对路径每个前缀实际 force 两份指派；分别检查条件 Hall、账单 LB、匹配允许性。
- 验证整型上界值 U+const 至少为真实 \(T[G/H-R/500000-C/B]\) 的向上取整数，使用 \(\__int128\) 整数分子/分母，不依赖评分器浮点 log。
- 条件重建版本在每个非末前缀重新生成两份完整残余矩阵；再检查上界。
- 最后真实终点虚弧再次检查。

| 模型 | 随机实例 | Runs | 枚举排列（含两预算乘子） | 预算及几何可行排列 | 前缀/终点检查次数 | 失败 |
|---|---:|---:|---:|---:|---:|---:|
| rank-only | 112 | 224 | 1,479,424 | 234,354 | 2,310,418 | 0 |
| rank×mass | 112 | 224 | 1,479,424 | 234,354 | 2,310,418 | 0 |
| rank×mass + 每前缀重建 | 112 | 224 | 1,479,424 | 234,354 | 3,917,774 | 0 |

重复数据集比较的是不同模型或不同 μ 的验证，不应声称 672 个独立实例。文件 `rank_checks/{results,combined_results,conditional_results}.csv`。

## 5. 开发分数（非正式盲测）

开发诊断 8 道：D1-01…04（open/flat/chain/band）与 DS-01/03/06/07（500级压力）。纯 primal 内限3.8秒，基线是已生成正常4.12秒开发输出。早期运行的机时并发并非统一固定（除了后续开发复测），**不能作为正式同预算盲测**；仅用来发现约3分/题的明显质量缺口。所有 40 个 candidate 输出另经独立 local_scorer 验证合法。具体数据 `primal_development.csv`。

| 方法 | 首条 exact 平均 | 最终平均 | 基线平均 | 平均差 | 根界−实际平均 |
|---|---:|---:|---:|---:|---:|
| mass 单步 | 35.03333 | 36.64403 | 39.89732 | −3.25328 | 6.96423 |
| mass 两步 | 35.67664 | 36.95921 | 39.89732 | −2.93811 | 6.58015 |
| rank 单步 | 35.19873 | 36.70297 | 39.89732 | −3.19435 | 6.74113 |
| rank×mass 单步 | 35.16162 | 36.45905 | 39.89732 | −3.43826 | 7.08393 |
| 条件重建 mass | 35.93287 | 36.59559 | 39.89732 | −3.30173 | 6.94179 |

同一开发题 DS-01 的条件重建首条 exact 从 56.47484 提高到61.83968，但最终都没有超过 scaffold 的62.89503，更未达到基线65.74920。说明条件重建使某些较宽窗路径的累计费用更接近实际，却不等于根构造质量突破。

Rank-only 某些根界有意义的收紧：DS-06 40.24481→39.66062、DS-03 41.74328→41.40946、D1-02 47.17000→46.86513（训练因时限与 scaffold 切点可能不同，非严格同 H/μ 对照）。组合模式在相同总时钟只有分段训练，且桶较粗，因此没有稳定超过 rank-only；不要把联合价格族更强的数学事实直接外推成有限时间实验胜利。

暖启动 rollout：12道开发题，以旧 mixed baseline 的2.0秒开发输出为同实例 seed，额外1.95秒阶段；总计8852次完整候选尝试，0次接受改进，12个 seed 分值不变。此为开发诊断而非完整盲测；既有 seed 只在该诊断输入，正式 stage wrapper 可同次运行即时生成 seed，无需历史解。

## 6. 失败原因与下一步

1. **弧匹配机会损失不等于全路径代价。** 强制一个当前弧的条件界仍可在未访区中保留多个环、独立选择每条弧的累计模式；下一步只看最小损失容易消费整体更好的未来排列。
2. **秩一致性与累计实际点一致性是两个不同缺口。** 仅收紧 D slot 双边价格，并不能消除大量 A 弧实际累计点 optimism；主智能体的固定价格逐前缀账单审计显示弧强制与实际累计重价占主要差距。条件区间重建是针对后者的严格加强，但在当前限时下仍未变成提分。
3. **固定切点与预算乘子不是完整 primal 目标。** 全局线性化界严谨，但真实最优可能不被任何线性权支持；且预算上界若太松，局部贪心会在后半程被硬 B 截断。保留真实 nonlinear 最终评估、链对条件账单、Pareto 标签等，不把线性当前分数作为安全阈值。
4. **完整 rollout 也可能很弱。** 若 completion policy 与已有高分 seed 的结构质量差距大，那么比较许多候选仍几乎全为负，完整评估只改善单调性，不自动提高探索表达力。8852次零改进应作为拒绝本原型的证据。
5. 下一阶段建议优先将条件累计模式边界和链对预算界用于真正大结构变换或受限精确子图搜索；避免继续微调桶宽/温度/保留强度。对较小残余任务集，可探索精确秩同步、双指派交替环与 Pareto DAG 的联合分支。对大规模仍需新的 primal 表示（主团队并行研究分区树、弧块收缩、交替环全局融合）。子回路 DFJ 价格可从弧匹配直接移除一类不连通模式，但其已有其他智能体独立研究，不重复实现。

## 7. 声明

所有工作为独立研究原型，未进行比赛提交；没有使用输入指纹、存储官方答案或外部参赛者实现。这里的上界只针对当前测试数据和明确形成的松弛，不预测官方918分。由于单端 pure primal 在开发阶段明确落后，没有理由把它包装成成功算法。本阶段最可复用资产是精确条件矩阵重建、秩同步联合价格以及经过穷举核验的安全性，并不是已获得官方赛分突破。
