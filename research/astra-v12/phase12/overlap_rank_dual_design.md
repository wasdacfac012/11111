# V12 后续具体设计：稀疏重叠链簇、双指派、秩共识及定向 skeleton 全局邻域

Agent 2，2026-12-20。依赖 literature_chain_consistency.md、chain_pair_theory.md、chain_regret_rank.md。静态理论设计，无新原型、无新实验；不修改冻结盲测程序。复杂度是算法量级，时间分配仅为待验证工程预算。

## 1. 统一严格标量目标

固定 H>0, eta>=0，采用最小化能量 E(P)=-G(P)/H+R(P)/500000+eta*C(P)/B。真实 log score 除去实例固定系数为 log(Q+G)-R/500000。对任意预算可行排列，负 log score 除固定项 >= E(P)+1-log H-Q/H-eta。这是负 log 的切线下界和 eta*(C-B)/B<=0 的直接结果。E 的任意严格下界可换成 score 上界，但 E 的最优路线不一定是真目标最优。

整数化用已有缩放 T=10^10 等，对原始 min cost 弧项、链对转移收费以及常数均向下舍入；后续双边消息为同单位整数，严格正负相消，防溢出。相对应的严格 score 阈值须处理 log 转换误差，没有外向舍入保证则只作诊断、排序。真预算仍按原 C 比较。不能重复加旧 Smith 的完整费用松弛；可分别算界取较紧者，或严格拆分收费份额。不同 H 和 eta 的 gauge 不直接叠加。

## 2. 因子与全局共识

真实排列 P 诱导下列五类局部可行状态，均包含真实投影。

A. Pair factor F_ab：两链 DP，保留必要投影窗和前驱，基础费用 eta/B*f_ab(path)，同链与固定账单另计常数。选择 i 时另一链 b 进度 v_i,b，方向 z_ij=(i先于j)。任意计数/方向 unary price 可以局部结算。

B. Cut factor K_ijk：i,j,k 分别来自三条链，合法状态恰6种全序，其三个方向 z 与三条 pair factor 相等。基价0。先选这样的极小切簇，必要时升级完整三链 DP。

C. 稀疏 rank factor T_i：只为最冲突任务 i 建，i 属链 a，内部索引 u_i，变量为 t 和所有其他链计数 v_b。硬条件 t=u_i+Σ_b v_b、Lo_i<=t<=Hi_i、0<=v_b<=l_b，且计数为整数。基价0。与每个 pair factor 共享精确计数，与 slot AP 共享精确 rank。

D. slot AP Y：任务位置一一指派，窗与安全必要 rank 约束，基价0；与 T_i 的 t 相等，与弧 AP 的入/出 rank bucket 相等。

E. 弧 AP X：选入出匹配含 dummy 的 cycle cover。每物理弧 i→j 可选 rank-mode t，i 在 t、j 在 t+1，两个任务窗口同时满足，排除必不可能的物理弧。dummy 首弧仅 j rank=0，尾弧仅 i rank=n−1。基价 -g_ij/H+r_ij/500000，dummy按真目标计。松弛允许多环，不能直接当输出。初版不额外扣全量 chain regret 弧账单以避免重复计费；若额外扣除必须严格拆账单份额。

每个共享变量 x 的两因素 A、B 间存消息 m(d)，A 能量加 m(x_A)，B 减 m(x_B)。例如每任务 outgoing/incoming rank bucket = b(t)，slot AP 加相反号的两个价格，X 的 mode 在两端对应桶付款。对真实 P 所有共享等式成立，价格抵消，原始费用和收益风险各出现一次。故对任意价格，

D = const + Σ_factor min E_factor <= E(P)。

证明是真实局部状态可行，逐因子最小值不大于真实状态能量，再合计得到结论。不要求局部最优解彼此一致，不受消息是否收敛影响。整数化时 E(P) 是相应缩放向下近似。全模型仍是松弛。

## 3. 向量共享变量的精确双对偶坐标更新

固定其它价格。对任意有限域的共享变量 d，在两因子中精确求 a[d]=min_(x_A=d)E_A、b[d]=min_(x_B=d)E_B。向 A 追加 theta[d]、向 B 减 theta[d] 后，两个 min 之和：

g(theta)=min_d(a[d]+theta[d])+min_d(b[d]-theta[d])<=min_d(a[d]+b[d])。

取 theta[d]=a_min-a[d]，A 的可行边际均变为 a_min，B 变为 b[d]+a[d]−a_min，达到等号。反过来 theta=b[d]-b_min 也达到等号；优先选择整笔转移避免分数。精确增益 Delta=min_d(a[d]+b[d])-min a-min b>=0。只有两侧全体 argmin 集合不交时严格正；某两个任意 tie-break 最优状态不同不代表严格正。若 d 在一因子不可能则可安全移去另一因子该域，因为真实状态必须共享同一 d；域交为空证明无全局补全。不可用 INF 直接算差价。

### 3.1 Pair/triple DP min-marginal

Pair forward F(u,v)、backward D(u,v)，选择 i 的合法弧强制另一链进度 v 时最优值 M_i(v)=F(u,v)+c_i(u,v)+D(u+1,v)。每个 i 扫描 v，即全部计数 min-marginal。方向 i≺B[w] 取 v<=w 的前缀最小，反向取 v>=w+1 的后缀最小。所有 pair 全部边际总 O(n²) 时间和空间；三链 DP 的方向/计数 min-marginal 扫遍第三维转移后取 min，单簇 O(product(l_a+1)) 时间空间。

一次 unary 更新仅影响该 pair 的一行/列转移费用，重算受到影响的前向/后向锥，最坏整个表 O((l_a+1)(l_b+1))，其它 pair 不重算。三链类似。必须记录 DP 版本号；每次更新后其它边际失效，不能用旧边际批量转价却仍宣称每步单调。

### 3.2 Rank factor 的精确离散卷积

T_i 当前能量可写 Σ_b p_b(v_b)+q(t)，t=offset+Σv_b，t 在窗内。按链顺次处理计数做 sum DP，状态(b,s)，转移 v 将 s→s+v 加 p_b(v)，终点代价 q(offset+s)。用 F/B：

minMarg(t)= F[k,t-offset]+q(t)；
minMarg(v_b=d)= min_s (F[b,s]+p_b(d)+B[b+1,s+d])。

时间 O((n+1)Σ_b(l_b+1))=O(n²)，空间 O(kn)，全计数边际一次扫描得出。一次价格更改可重算受影响前后缀，最坏 O(n²)。与已有单弧 rank hull 不同：此处只为选定 task 做**真实离散 rank 等式**，且把同一个公共 pair path 的计数和 slot AP 联系起来，不是每个弧独立选择廉价 counts。

### 3.3 双 AP min-marginal 和一行动态更新

当前 min AP 最优匹配 M，dual u_i,v_j，非负 reduced r_ij=w_ij-u_i-v_j，匹配上为0。列 c 的匹配行 owner(c)，列图 c→d 权 r[owner(c),d]。固定行 i，c0=M(i)，反向稠密 Dijkstra 到 c0 给整行最小强制值：

M_ij = APmin+r_ij+dist(j,c0)。

证明：固定 i→j 挤掉 j 原有匹配行，从 j 沿交替路径把占用串移到 c0，最短路给最小额外费用；其它交替环非负不必支付。j=c0 时损失0，不可达 INF。一次 O(n²)，不是 n 次 Hungarian。列同理。

Y_i 的 slot 强制值即上述 M_it，bucket marginal 在 bucket 内取 min。X 每物理边 w_ij=min over mode t 当前能量。强制行 i 的 outgoing bucket d：

a_i[d]=min_(j,mode t:b(t)=d) (M_ij+w_ij(t)-w_ij)。

incoming bucket 类似按列。mode 只需在 t 或 t+1 跨桶处断段，每段两端价格固定，最多 O(#buckets) 段；保留所有可行 mode。由窗口交给每弧有效 t 区间。请求单行 min-marginal O(n²+n*buckets)，初始化边权 O(n²*buckets)，空间 O(n²+n*buckets)，避免 n³ mode 数组。

一次 slot unary 改动只改 Y 一行；出/入桶 unary 只改 X 一行/列。重算该行权重、保留其它匹配边和 dual，调整新行 u_i=min_j(w'_ij-v_j)，删除旧匹配，做一次增广 O(n²)；列变动转置。调整行 u 后全 reduced cost 非负，其它匹配仍 tight，增广恢复最优。初始两 AP 仍各需 O(n³)。若当前 AP 只是近似解，上述 min-marginal 不能称精确，更新也不能保证真实 dual 单调。

## 4. 懒分离的严格正增益证书

先 decode 全 pairs 最优路径，生成方向 tournament（同链固定）。找 i→j→k→i，三条边均为其各 pair 严格偏好。对应3个逆向额外费用 d1,d2,d3>0，创建零基价6态 K。对每个三条不同的 pair，向 K 整笔移交该方向 profile a[d]-min a（pair 追加 min a-a[d]，K 付反号）。三 pair 的 min 各不变，K 的每个合法全序必反转至少一条原成环偏好。因此 **新增切因子必提高当前界至少 min(d1,d2,d3)>0**。这是直接的严格收紧证书，比新因子任意微小价格可靠。若有方向 tie，仍合法但不能保证严格正；不可行方向硬排除/传播。

位集 Out[i]、In[i]。对边 i→j，Out[j]&In[i] 给可能的 k；按逆向损失高的边优先采样，交集只提取若干 k，不要求找所有最强三环。初始化 O(n²)，最坏 O(n³) 三角，空交检测约 O(n³/word)。一对 pair 的当前边际若变则相关候选标记 dirty。对高冲突反复出现的同三链 abc，若预估状态预算许可，升级为完整三链 DP：把这些 K 的所有能量/价格合成三链 path factor 的 Σ_K E_K(project(P_T))，pair 侧消息保留，原 K 删除。任意三链路径的局部 K 状态合法，所以新因子最小值>=旧各 K 最小值之和，替换不降低界。方向价格可用每任务向另外各链的前/后缀价结算，普通转移 O(维数)。切因子与融合因子不能同时计价。

Rank factor 也有类似即时收益证书：对某 i，当前各 pair 的 count min-marginal a_b[d] 和 Y_i slot min-marginal y[t]，从互不相同的 pair 及 Y source-flat 移交 normalized profiles，其他因子的 minima 不变。新 T_i 最小值

min_(t=offset+Σv_b, t∈window) Σ_b (a_b[v_b]-min a_b) + y[t]-min y

由离散卷积精确求得。若所有最优计数和最优 slot 的组合都不满足 rank 等式，则严格增益正。可先用 decode rank 差/窗违比较筛出少量 i，才付 O(n²) 计算此真实证书。后续若两个 T_i 共享 pair，前一次转价会使后一个的预估失效；必须重新计算。对新 T_i 可做一般 count/slot 向量更新不断改价。

## 5. 4.3秒中控制工作量的伪代码

    incumbent = mature_valid_route(deadline1)
    H = Q + gain(incumbent); eta = one_fixed_choice
    initialize Pair, X, Y exactly if work budget permits
    LB = sum min factor + constant
    while before dual_deadline:
        refresh dirty pair profiles
        sample high-price three-direction cycles via bitset
        shortlist rank discrepancies and AP slot/bucket mismatches
        select using actual Delta / measured affected-table work
        if new triangle:
            source-flat transfer three current direction profiles into K
        elif new rank factor:
            source-flat transfer current count and Y_i slot profiles into T_i
        elif existing shared vector:
            recompute both valid profiles; do exact update if beneficial
            refresh affected factors (AP one augment)
        elif many K on same three lanes and table fits:
            merge K into one triple DP
        verify lower-bound nondecrease / explicit infeasibility
        record disagreements and certificates
        if possible global consistent direction decode: true eval
    select conflict-driven W and run bounded skeleton neighborhoods
    return best actual legal permutation

时间安排仅是待开发验证的初始预算示例：0–2.0秒成熟保底构造，2.0–2.7初始化 pair/slot和弧AP（优先复用已有 AP），2.7–3.35少量最强冲突因子和 exact update，3.35–4.0定向全局邻域；留0.3秒外限余量。实际足时检查最近一次实测更新耗时、状态表大小、n、剩余预算，及时放弃初始化或新簇。n=500 两次初始 dense Hungarian 未必能在预算内完成，故首先可只接 pair+Y+cut，然后接 X rank 价；若 AP 不能精确完成可用旧合法 dual 作诊断下界，但不得用其近似边际宣称单调。任何时钟分支均返回已真实验收 incumbent。初始化少量暂定 8–32 K、2–8 T、16 AP行更新仅是工作量示例，正式算法固定前须开发测试而非盲测后调参。

总计算量 O(n²*buckets+n³ + Σ受更新pair/triple表大小 + (#rankDP+#AP行更新)*n²) 加诊断和真实邻域；空间双 AP O(n²)、全 pairs O(n²)、rank factor scratch O(kn)、选定 triple table 的体积总和，K 的状态为常数。任何一个高体积簇必须先检查内存。非原 NP 难问题多项式精确求解。

## 6. 向已有高质量路线作定向非连续全局邻域

不把松弛最优路径粗暴圆整为最终解；从现场合法高质量 incumbent P0 出发。因子真实 gap_F(P0)=E_F(P0_F)−min E_F；某特征方向、计数、slot 的 minmarg_F(x(P0))−min E_F <= gap_F，用作修正压力。不能把这些压力相加成预期实际提分，切线也有误差。

挑选小集合 W（初始 k≈4–8，可远距离不相邻）：
- 当前三环 cut 内高损失端点，尤其与 P0 方向相反且 min-marginal 明显更优者；
- rank 因子低价 slot 与真实 slot 差异大者；
- 弧 AP 与真前后继意见不一致、候选弧约化价低且真 gain-risk 有明显空间的端点；
- pair count 的高压跨链相对顺序端点。
可加入某拟移动任务希望连接的少量远端邻居。将其他 n−k 项按其在 P0 的相对次序固定为 skeleton S（不固定绝对位置），自由 W 可在整个 skeleton 任意排列和插入。P0 必属于该邻域，任务可跨数百项而非仅连续区间。上述松弛方向只用于选择 W 和转移排序，不能无证明地把它硬固定。

状态 (t,mask,last)，j=t-popcount(mask) 为已选 skeleton 项数。下一步只有 S[j] 或任何未选自由项。对每任务预计算 reqSkel=max(所有 skeleton 前驱序号+1)、reqMask=自由前驱 bitmask；需 j>=reqSkel 且 mask 含 reqMask；真位置 t 满足 Lo/Hi。真实账单增量 (tokenPrefixSkeleton[j]+tokenSumMask[mask])*fee[next]，gain/risk 按真实末任务弧累加。真 C>B 立即排除。若未选项已过 deadline 则失败。真实前缀集合相同且 last 相同意味着任何未来合法补全集合和增量相同，故同一状态以 (G高,R低,C低) 支配可安全删；全保留 Pareto 能精确优化该受限邻域，但最坏指数多，不是原问题全局最优。

滚动 t 层，限制每状态标签 L、最大 expansions/time，保证任何输出真验收。有限 L 是启发式，可能丢最优；至少持续保留 P0 为外部 incumbent。候选标签以真实 Pareto、最小费、若干确定切线分数排序而非把单切线当真目标。每层 O(2^k(k+1)L) 标签空间，生成时间 O(n 2^k(k+1)^2 L)，朴素 pairwise dominance 再乘 L。路径恢复可为标签存自由项插入序列及对应 skeleton 下标（k小，各下标16bit），不用全量保存 n 层 parent；复制此序列多 O(k) 因子。精确状态/几何剪枝不依赖特定样例。

### 6.1 复用价格的严格 prefix gap 剪枝

对真实完整排列，D + Σ各因子真实 gap 恰为缩放后的能量表达。各 gap>=0，所以对任意前缀，累积已经确定的不可避免 gap 得到严格的条件能量下界。对配对一致消息，局部 gap 并没有重复索取真账单，因为全局能量拆分已经证明确切。
- Pair：每次真实选择导致对应 pair 的 edge+D(child)-D(parent)>=0；沿真实完整投影 telescoping。Triple 同理；合法投影转移必须检查。
- X: 已定真实邻接 i→j 和真实 rank mode t 的 w_ij(t)-u_i-v_j>=0；dummy 首尾按真定义。Y: 已选任务 i 的真实 slot t，Y_it-U_i-V_t>=0。精确 AP 对偶使完整 reduced-cost 和恰为 gap。
- T_i: 一旦选择 i，其所有 counts 及 rank 都已确定；局部真实能量减 min，计一次。
- K: 三任务全被选择后方向全定，取 factor gap 加一次；也可随着方向逐步确定，从6态条件 min 的上升量累计。用标签保留的自由插入序列可恢复这些比较。若代价太高则暂不累计这些额外 gap，仍安全。

每个部分前缀积累的 gap 乘上整数/规模对应单位，D+gap 为原切线能量下界；转成严格 score 上界来剪掉不可能胜 incumbent 的 prefix。不得将 E 误作真账单。若没有可靠 log 外向舍入则不用于严格 score 剪枝。真预算可独立调用已有严格 bill lower bound。Pareto 真 G/R/C 支配不要求 gap 也支配，因为真实未来增量相同已经足够。

对 skeleton DP，j,mask 决定进度向量 q；可由预计算的 skeleton_j 各链进度+mask counts 得。标签只加必要价差。单选择附加开销 O(k_chain+incident_triples+incident_K)，rank 因子的 counts 若需计算 O(k_chain)，只启用真正收紧的少量额外项。严格前缀价剪枝也可用于非 skeleton 的 B&B，但回溯仍指数。

## 7. 最小落地次序及停止条件

1. 先实现六态 K、pair min-marginals 以及新切的必提升证明。小规模穷举验证每条强制方向边际、账单下界与每次价转移。用实际高价方向选 W，与同等时限随机W/旧构造对照，先检验是否真正改善得分。
2. 接 Y+少量 T_i；验证计数-秩卷积边际与小枚举，更新某行后的 AP 与重跑 Hungarian 相同。
3. 接 X 模式桶共享价，完整核验所有真实弧 mode 的可行性、dummy 和真账单；用开发 witness 检查全程价格抵消。
4. 合成 prefix gap 严格剪枝和 skeleton Pareto 邻域，开发冻结后再正式盲测。若仅根界收紧而实际高分邻域无稳定提升，保留证书，不占竞赛时钟。

区别既有软 Gibbs、transport 价及束宽调节的结构在于：全路径计数－slot－相邻弧模式的严格多因子共识；可验证的多值精确坐标增益；按真实冲突懒生成常数级三环 cut；高质量 incumbent 的非连续全局任务邻域。当前没有新实验可证明速度或得分突破，尤其不保证官方918。
