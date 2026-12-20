# 盲测期间静态交叉审计（Agent1）

范围：逐行阅读 twoend_theory.md、AstraTwoEnd.cpp、chain_pair_theory.md；交叉查看依赖的 primal_model.hpp、incremental_assignment.hpp、old/AstraJoint.cpp、chain_pair_budget.hpp、chain_regret_arc.hpp、chain_triple_budget.hpp、chain_regret_rank.hpp、AstraChainPair.cpp。仅作静态分析；未运行求解器、未修改冻结代码或正式实验文件。

## 一、重要发现：向外舍入的条件值一致性

原始根上界仍安全，但条件弧实际有利舍入值未必≤事先取桶极值的根矩阵值。因此“双端每步损失均非负、条件上界严格单调不增”的实现断言需额外处理。

源位置：
- old/AstraJoint.cpp 的 Edge::price/positive/val/modes。真实累计费用 f(s)=整数仿射项+Z(s)−Z(s+d) 为凸函数；m 由真实差分二分取得整数极小点。Edge::val(s) 实际为整数仿射项+floor(Z(s))−ceil(Z(s+d))，是 f(s) 的向下近似。
- primal_model.hpp:119–124 的 arcActual 对实际 s 同样单独使用向下近似。
- AstraTwoEnd.cpp:210–214，如果 actualA>wa 或 actualD>wd 抛异常；main 354行捕获并输出已有合法 incumbent（若存在）。

真实 f(m)≤f(s) 不能推出 val(m)≤val(s)：分别 floor/ceil 的误差随 s 改变，最多接近2个账单单位。根矩阵利用 val(m) 作为真实 f(s) 下界是严格安全的；但 val(s) 可能更低，actual 向上权重就可能比根矩阵更高。

### 手工反例

n=10，初始偏置 alpha=beta=0，全窗、无前驱，预算足够。C:(o=1,p=1)，D:(o=22,p=1)，8个任务（含 A、B）均(o=10,p=1)。Smith 顺序为 C、8个等比例任务、D，等比例段 [1,81]。在该段 Y(s)=1+(s−1)/10，Z(s)=1+2(s−1)+(s−1)^2/10。

对相邻 A→B，d_A+d_B=20，真实 f(s)=F_A(s)+F_B(s+10)=0 在等斜率允许区间。根弧累计可行区间 hull 包含1和22；真实极小 m=1（最小零差分点）。
- s=1: Z(1)=1、Z(21)=81，均整数，val(1)=0。
- s=22（真实路线 D,A,B,...，D 先放）: Z(22)=87.1、Z(42)=251.1，同样真实 f=0，但 floor(87.1)−ceil(251.1) 比真实差少1，故 val(22)=−1。

在未定价根矩阵（width=0），c.charge(0)=0，c.charge(−1)=floor(−Tη/(4B))≤−1。因此 actualA≥对应 root arc 权重+1。此为数学反例，不依赖随机种子或浮点训练。

### 修正建议

最终真实线性松弛的某弧权有两个有效上界：(1) 实际 s、实际桶重新向外舍入权；(2) 该 root 矩阵单元（其 mode 极值覆盖真实 s、真实桶）。因此建议将固定实际权改为 min(W_root,W_actual_rounded)。若任一是禁止标记保留禁止。这仍≥真实权，并恢复非负条件损失和单调上界。slot 同样作 min 保护；其本身是有限桶最大值，通常无该误差。所谓“精确损失”指选定整数放松矩阵的匹配灵敏度，非精确真实非线性分数。

当前 TwoEnd 在异常时保留已核验路线，不会因这个保护输出非法路线，但可能丢失合法构造机会。此前穷举无误不排除该舍入反例；本审计没有运行该测试，不计入正式失败统计。衍生算法如有同类 actual≤root 断言应核查。pairLookahead 的 optimistic reduced cost 依赖此关系作条件界；当前主要用于排序，非证书剪枝。

## 二、双端 Hall、前驱及固定账单

原任务均为单位位置长度。区间二分匹配可行 iff 对每个连续位置区间，完整包含于其中的任务窗口数≤其长度。删最左 l 和候选 j，新违反只能来自原含 l 的 Hall 紧区间；所有这样的紧区间同时不受损 iff j 的有效 Hi 不晚于最早紧截止日 T。右端对称。AstraTwoEnd.cpp:64–88 正确裁剪 Hi→min(Hi,r)、Lo→max(Lo,l)，这一点双端必需。

hall() 仅检查边界累积数和空窗，不能作为任意剩余窗口的完整 Hall 判定器。iff 依赖根匹配可行及每次合法删除保持可行的归纳前提。若任意输入/状态不满足前提，边界检验可漏内部区间违反（漏剪，不误剪真实补全）。
前驱 u≺v 经传播满足 L_u<L_v,U_u<U_v；若纯窗匹配中逆序，交换位置仍在各自窗内，并严格降低固定合法拓扑序逆序数，有限次得到拓扑匹配。固定段 pred/succ 检查防止未安排任务应在已固定端点外，交换仅动中间段。graph.build 后按祖先/后继数收紧原窗，由于前驱链上的祖先与后继包含严格，原前驱的窗单调性保留。预算不由 Hall 保证。

pairInit 的 Hi[i]≤Lo[j] 强制 i 在 j 前正确，因为不同任务不能同占一位置。双端 lb 记录所有已定方向的实际费，dl/dr 分别加一端后新增已定方向的费用增量；每步只计一次，终态正好真实 C。非法方向 delta 可负，合法几何扩展不会选择该方向。pairInit 在 graph.build 更严格窗前运行，可能预算界较松但仍有效。
fallback 中 State::choose 读取尚未 c.build 的全局 c.O（静态零），lsum/rsum 尚不具意义；但 fallback 只使用位置、mask、delta、eval，不使用这两个和估值，当前安全。若以后继承 fallback 中间状态给模型，需重算真实 c.O 累积。
固定左侧 arc s_a=lsum−d_a（虚点0）、槽 s_j=lsum；右侧 s_j=W−rsum−d_j，各是全局真实累计起点。剩余弧行为{左末}∪M、列 M∪{右首}；M=空时唯一 stitching 弧计价。状态几何和账单推导通过。

增量 max AP：任一含强制边的新匹配与旧最优匹配差分交替环总约化损失非负，含被强制边的最低损失=约化损失+最短返回路径。force 的 clipped 势移动与三角不等式相符；删行列后仍有完美紧匹配。incremental_assignment.hpp 的逆/正树、owner/mate 翻转及 u/v 符号与证明一致。正常权范围4e13，n≤501 时两可行匹配总权差≤2·501·4e13<2^56，TwoEnd 有限损失 sentinel 不会误删正常有限匹配。
两事件 lookahead（222–257）同侧连续两弧涉及不同弧行列和位置行列，parent 对偶条件损失可相加并取所有第二候选 min。真实补全至少两剩余任务时必有某实际第二任务，窗/前驱/账单过滤保留它；所以无任何第二模式可作必要条件。不过不是精确两边共同强制匹配损失；该 key 仅为排序（且需注意第一节舍入）。
只选择某端，在该侧全部候选完整分叉前提下仍覆盖所有补全；实际保留两个备选、350项前沿、时间截断，仍为启发式，不能由队列耗尽证明全局最优。

## 三、根模型训练和整数证书适用边界

任意 H>0、η≥1 时对数切线及(η−1)(1−C/B)≥0形成严格线性上界。零质量、n=1 单独处理。浮点拟合价格质量、稀疏候选 top-k、有限迭代本身不损伤严格性：Check::verify 发证对全弧/槽模式用整数桶价（真实路线抵消），前驱价格平方得到非负整数。两矩阵和实际计价必须来自同一价格；primal_model.hpp 若拟合 bound 比初始差则整体退回未定价两表、零 slope，正确。不可将不同价格模型中 A、D 部分最优值各取较小再相加。
弧累计区间 hull 可能含不可能 s，属安全放松。Z0 单向 floor/ceil、gain 向上、风险线性（T/500000 整除）、位置修正向上、常数账单向下，均满足max上界；第一节发现的是两个有利舍入值之间的单调性，而非根证书方向。
exact::exponential 的截断缩放级数、逐步平方上下端点及整数范围保护与目标相符。TwoEnd.cannotImprove 以真实可行 incumbent 下端点与严格上端点比较，而不是把 incumbent 线性分数当真实下界，方向正确。

实现限制：
- JointModel::build 依赖全局 routing::c、graph、opt，只安全使用一次。Cost::build 的 which.push_back 未清空，graph.edge/row/col、Smooth 数据也可能残留。未重置前不可同进程反复换 H、μ、α、β 或实例并保留旧 JointModel。AstraTwoEnd 主程序只建一次，当前不存在重入错误；若将来宣称动态重拟合或多模型切换，需独立对象/完整重置。
- 根界工具存在数值越界拒证；软截止不能严格阻止单次昂贵矩阵扫描、匹配或训练 objective 超过预计耗时。异常后可只有低质保底或无输出。这是执行边界，不能据 O(n³) 就断定满足4.3秒。

## 四、链对/链弧及三链簇审计

chain_pair_budget.hpp 的 hardBefore 只使用真实传递前驱或窗口必然顺序。在输入有合法路线的假设下无环，二分匹配路径覆盖的链内顺序固定。任一原路线投影到两链 t=u+v，真实 rank=t+之前的其它任务数，故窗口交集 [t,t+outside] 是必要条件。needA/needB 是另一链必选前驱最大下标+1；循环按下标递增覆盖正确。每步输出×另一链剩余价格逐对计算，链内另计，按链对 min 后求和≥原逐任务对 min，同时≤任一真补全账单。
Prefix::committed 每次减 remainingPrice 后加当前输出×其它全部未访问任务价格，已定 pair 费用无重计；remaining 以 within/各对 D 单元差值更新，末态0。合法 prefix 的 next/take 恒等式成立。
API 限制：Prefix::delta/next/take 仅验链头与 D 单元有限，不能保证该转移自身在所有投影合法；不能用作完整几何验证。AstraChainPair 调用者另检 Lo/Hi、criticalLeft、preds、链头，合法 prefix 可用。此前报告已有“检查转移自身允许而不仅仅两D有限”的警告，保留。

RegretArcModel 构表检查 projected rank/window、need、before/after 有限，δ≥0 是 Bellman 最优性；真实投影相消 C=LB+Σr_i。真实 i→j 同链必为链内相邻，第三链进度不变；异链则交叉两进度固定 idx(j)、idx(i)+1，第三链不变，取 min 安全。虚首/尾其它链分别进度0/满。闭合巡回中每实点恰两次入/出，E_ij≤r_i+r_j，ΣE≤2(C−LB)，故账单费用除2进入线性弧上界的证明成立。只能与另一完整账单 score 上界取 min，不能重复加两个费用界。

任一三链合法投影继续投影到其中两链合法（第三链变为额外任务，同样满足全局窗必要区间），跨链费用拆为三组二链，所以在真实可达 prefix 上 D_abc≥Σ三组 D_ab。选不重叠无序链对的三链簇替换对应费用，不重复计费；贪心选择不能称最优。所有三链状态总数 O(n³)，实际实现k≤32防过高开销，仍须用实测内存/时间判断。
另审 chain_regret_rank.hpp：整数凸包叉积 int128，分数进度及跨越不可行离散点是安全松弛；归并递增边际 slope 得连续凸分配最优。at() 对负分数也 floor；真实 regret≥0，max(0,res)仍为下界。注意调用者进度范围必须包含真实进度，不能因假设删掉真模式。

未发现上述链对账单、链弧两次分摊和三链不重复计费证明的数学漏洞。旧 lattice Potential::cost 和 Assignment bridge 与链对部分思想重合已在 chain_pair_theory.md 顶部披露，正确。

## 五、结论

本轮最实质发现是实际弧向外舍入值 vs 根弧矩阵的单调一致性（提供手算反例及安全 min 修正）；根上界不因此失效。Hall、双端真实账单、交替环灵敏度、链对/链弧及三链条件界在明确前提下通过静态审查。另应披露 root 全局数据不可重入、前缀 API 非独立几何验证、双端 Hall 归纳前提、实际搜索启发截断。没有将未经独立实验复核的静态反例作为正式运行失败统计。


### 盲测冻结 A 的相关扩展检查（静态）

冻结版本 `frozenA/phase12/rank_primal_model.hpp`、`conditional_model.hpp` 亦使用 `e.val(clamp(e.m,...))` 和实际位置 `e.val(s)` 的独立 floor/ceil，故同一反例机制可出现于 rank 模型、rank×mass 模型和条件重建模型。但 `frozenA/phase12/AstraPrimal.cpp:236` 计算的 `loss` 并未断言非负，亦未将其用于严格的目标值剪枝，只用于候选与队列的启发式排序。条件重建记录的 `old-x.bound()` 同样不保证非负。这不是正式盲测合法性缺陷；无需修改冻结代码。若未来使用精确分支限界，要区分“每个 UB 对本状态真实路线都上界有效”和“子状态 UB 不超过父状态 UB”的两项性质。后者可用 `min(parentUB, childUB)` 显式实现，或给每个共同允许格做 `min(parentCell, tightenedCell)`（必须保留合法的禁边语义、同一模型价格与同一单位）。
