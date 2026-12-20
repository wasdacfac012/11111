# 链对 regret 的秩同步：下凸包资源分配（V12 后续）

本文件延续主智能体的整数 chain-pair DP，区别于已存在的 V11 lattice optional Assignment。V11 已把每对链投影费用的非负转移 regret 分摊给相邻两任务，并独立最小化每个第三链进度。本节新增 **实际秩是各链进度之和** 的耦合条件。

## 1. 基础恒等式

链 a 的第 u 项 i，另一链 b 已执行 v 项。设链 b 的剩余输入价格 P_b(v)，D_ab(u,v) 为主模型 pairwise DP 最小未来交互账单。合法转移 regret：

r_{i,b}(v) = o_i P_b(v) + D_ab(u+1,v)-D_ab(u,v) ≥ 0。

若链中某转移违反前驱或投影窗则不可用。实际排列对应每链进度向量 q，每次增加一个分量。任务真实超额账单：

rho_i(q) = Σ_{b≠lane(i)} r_{i,b}(q_b)。

对每对链，D 势差在实际投影路径上相消；各对任务账单和、不依赖跨链交织的同链账单及固定 C0 得到

C(P)=C_chain+Σ_i rho_i(q_i)。

其中 C_chain 等于固定账单+全部同链账单+每链对根 DP 最值；对真实 P 是精确等式，不是近似费用。

## 2. 相邻任务的条件秩

设物理弧 i→j，i 处于实际位置 t_i。若两者同链 a，必有 j 在 i 后一项，q_a=offset(i)；若不同链 a,c，q_a=offset(i)，q_c=offset(j)。在两任务之间所有其他链 b 的计数不变。

固定跨链 regret E0：
- 同链：0（忽略两任务自身链 regret）；
- 不同链：r_{i,c}(offset(j)) + r_{j,a}(offset(i)+1)。

其余独立表 f_b(v)=r_{i,b}(v)+r_{j,b}(v)。已有链 regret 弧界为

E_ij=E0+Σ_b min_v f_b(v).

但真实 rank 满足 t_i=Σ q_b。令固定链进度之和 q0，新增约束 Σ_b v_b=t_i-q0。在任意真实弧上：

E_ij ≤ min_{整数 Σv=t_i-q0} [E0+Σ_b f_b(v)] ≤ rho_i(q_i)+rho_j(q_j).

精确离散卷积每弧 O(n²)，全图 O(n⁴)，不适于500。下面给出 LP 凸松弛。

## 3. 定理：下凸包与斜率归并

对每个第三链 b，把有限的离散点 (v,f_b(v)) 构造下凸包函数 h_b(x)，允许 x 在最小、最大可用计数之间连续，甚至跨过离散不可行洞。原点 f_b(v)≥h_b(v)，故

R_ij(t)=E0+min_{Σ x_b=t-q0} Σ_b h_b(x_b)

由原整数可行组合诱导，R_ij 是条件弧账单下界。它在 t 的可行区间上为分段线性凸函数。

构造方法：

1. 对各 b 按计数升序扫描可用整数点，维护斜率严格递增的下凸壳；如果相邻两段斜率不增，弹出中间点。使用 int128 交叉乘法比较斜率，避免浮点不稳定。
2. 从各 hull 第一顶点出发，初始公共计数 L=q0+Σ min v，代价 E0+Σ h_b(min v)。
3. 每个 hull 边段 e 有正整数长度 Δv_e、整数代价差 Δf_e，斜率 Δf_e/Δv_e。把所有段按斜率升序归并。达到目标总计数 t，需要从起点增加 t-L 单位。“先用最小可用斜率”的连续资源分配是最优，因为各个 hull 的内部斜率已递增；任何把单位长度分配给较高斜率却还留较低可用斜率的方案，交换一小段可不增成本。故贪心归并给出最小卷积。
4. 使用整段的代价差；仅最后部分使用分数 Δf*partial/Δv。对该最终分数做向下整取（负数须向负无穷整），得到严格整数下界。

任一区间 [l,h] 上最小值由凸函数最低点（所有负斜率段使用完时）截断到该区间求得。单弧所有 rank bins 可复用 hull sum；现实现对各段排序，每弧 O(n log n)、空间 O(n)；若 k-way merge 各已排序 hull 可 O(n log k)。全弧构造 O(n³ log k)，仍需针对500与4.3秒评估成本。现仅在 witness 弧上做诊断，不声称完整 solver 已高效部署。

单任务槽位代价 R_i(t) 完全类似：固定自身链 offset，独立表仅取 r_{i,b}，Σprogress=t。复杂度全任务 O(n² log k)。

## 4. 秩价双指派与无重复账单计算

对任意 β∈[0,1]，账单恒等式可写成

C=C_chain + β/2 Σ_{物理弧(含虚点)} [rho_i(q_i)+rho_j(q_j)] + (1−β)Σ_i rho_i(q_i).

虚点 rho=0。每实任务恰计入两条弧，所以此式严格等于原账单；不能直接将两份完整 regret 全量相加。

在弧模型的 rank mode[t]，费用扣 β/2 R_ij(t)。在任务-位置指派 D_it，费用扣 (1−β)R_i(t)。两边分别乘 η/B，并按 maximizing upper bound 做向外整数舍入。秩桶出/入价在弧两端加，任务实际位置处抵扣。对真实排列各价严格相消，前驱 λ≥0 加价非负。故仍是合法双指派上界，并且每个 mode 的 regret 刻画比不考虑总进度独立最小值更强。

若还用 Smith 累计恒等式 C_Smith+...，只能对两份完整账单表达做凸权组合（γ C + (1−γ) C = C），不能叠加双份账单。也可直接使用下面2资源链 regret model，避免 Smith 标量近似。

## 5. 同时引入真实累计输出量

链 b 前 v 项的 padded 输出量累计 D_b(v) 已知。弧 i→j 的实际累计起点 s 满足：

Σ_b D_b(v_b)=s-s_fixed，Σ_b v_b=t-q0。

任取实数乘子 λ,ν，对任一真实可用 t,s：

E0 + λ(t-q0) + ν(s-s_fixed) + Σ_b min_v[f_b(v)-λv-νD_b(v)] ≤ E_actual。

若弧的 mode 为 t∈[L,H], s∈[l,h]，则将乘子项分别取各区间端点最小值，得到严格该 mode 下界。可选择多个固定乘子并取最大，保持有效性。完整2D凸包/LP可进一步提高松弛，但未在本轮实现。其难点：每个 mode 训练额外资源乘子代价高，时间预算有限；优先考虑秩-only hull 的实际效果。

## 6. 条件进度

给定当前合法前缀 progress q^0，未来真实各链计数必 ≥q^0_b，因此可把每表下限改为 q^0_b，重新求 hull，仍为严格下界。若固定 t 为当前首个未排位置 t=Σ q^0，那么这些下限和总数约束蕴含每个 v_b=q^0_b：真实下一任务/当前弧 regret 可精确计算，不需做凸松弛。对于固定的远期秩 t，窗口还给出每链之前必须已排的 deadline 数、尚不能已排的 release 数，进一步限制 v 的上下界；按 rank bucket 取最宽端点界，仍保持安全。

沿已知前缀在几何深度重建 regret 矩阵可减少实际重价 gap，但仍未提供完整 primal 搜索解决方案。

## 7. 独立开发机制审计（非得分实验）

实现：`chain_regret_rank.hpp`（RegretRankHull、RegretRankModel）、`AstraChainRankAudit.cpp`，编译 `g++ -O3 -std=c++17 -march=native AstraChainRankAudit.cpp -o chain_rank_audit`。输入题面和当前开发数据合法 witness 文件，仅诊断，不用于正式 solver。

对35开发题，链数≤32的13题检查了整个 witness 的每个相邻弧：
E_base ≤ E(原根窗rank范围) ≤ R(真实rank) ≤ R(已知真实prefix,rank) = 实际两任务 regret。
同时 Σ实际 task regret = bill−C_chain，全部通过。2例真实超额账单为0；11例 arc gap 正。

以原始账单单位加权汇总：

- 原根弧 rank 允许区间的 hull 最小值，捕获独立 E 到真实相邻 regret 差距的 8.35446%。
- 真实精确 rank 下的 hull，捕获 36.40181%。
- 单任务精确 rank 槽 hull 捕获真实超额账单的34.36334%（无rank时各任务独立最小可为0）。
- D1-03: ΣE 35,598,901,172 → 精确rank 188,477,912,511，真实403,854,631,878（捕获41.514%）。
- D1-13: 捕获43.234%。
- DS-06: ΣE 236,144,586,690 → 精确rank 765,743,580,428，真实1,926,191,056,686（捕获31.336%）。
- 其他逐题见 `chain_rank_audit.csv`。13个已知 witness 的弧 hull 审计耗时均≤0.107秒（包含 RegretArcModel 构建），不包含全弧 rank price matrix，也不能作为4.3秒完整求解时间。

这是条件下界紧致度的证据，不是根双指派上界已缩小相同比例，更不是实际 score 提分。独立一般随机多表穷举由 Agent3 后续验证（盲测完成后再启动 CPU）。研究优先级：完整链 regret rank mode matrix + slot price，先比较固定 H/μ 的根界，再尝试严格 conditional prefix 构造；不要把正的界变化外推成官方918。

## 8. 完整 rank-synchronized 双指派原型与进一步核验

新增 chain_rank_joint.hpp（β=1，只使用链 regret 账单恒等式，不加 Smith 费）、AstraChainRankPrimal.cpp（mode0精确收费惰性分叉，mode1 rollout，mode2首次半程progress-conditioned重建）、AstraChainRank_check.cpp（小规模随机价安全性）、AstraChainRankBound.cpp（同一已验证 witness 固定 H/μ 的根界诊断）。构建：

```bash
g++ -O3 -std=c++17 -march=native phase12/AstraChainRankPrimal.cpp -o chain_rank_primal
g++ -O3 -std=c++17 -march=native phase12/AstraChainRank_check.cpp -o chain_rank_check
g++ -O3 -std=c++17 -march=native phase12/AstraChainRankBound.cpp -o chain_rank_bound
./chain_rank_primal auto 4.12 15076213 0 < instance.in
./chain_rank_check 14000000 517 1 < small.in
./chain_rank_bound same_instance_witness.out chain 2.4 < instance.in
./chain_rank_bound same_instance_witness.out mass 2.4 < instance.in
```

实际弧权：A_ij=max_{rank mode}[T gain_ij/H − T risk_ij/500000 − Tη R_ij(mode)/(2B) + rank-out-price_i + rank-in-price_j]。R_ij(mode) 是对应相邻秩桶的 hull 最小费用。任务位置 D_it 只包含双侧价抵扣、非负前驱乘子仿射项（β=1）。常数 T(η−1)−TηC_chain/B。真实弧及位置桶价严格抵消，dummy双侧价显式归零，使用旧工具整数向外舍入。

全弧模式缓存为平坦 uint16 编码(rank-bin pair)+I64 权值数组，以及 n² 偏移。每弧最多2K−1组；单调 Cursor 顺序读取凸 hull 各组最小值，每条弧全部组 O(n+K) 查询（hull构造排序 O(n log k)/O(n log n)）。全图模式缓存空间 O(n²K)，超过安全上限则拒绝构建保留已验证解；n500,K24 最坏约12M组×10字节，另有匹配矩阵、训练与regret表。发证后释放模式缓存。单路径逐步两次条件指派最短路 O(n³)，链头候选实际 regret 评估 O(k²/step)，冻结 residual dual rollout 为 O(nk²)。全局搜索仍因队列/分叉截断而为启发式。

mode2 条件重建：真实当前 progress 为第三链计数硬下限，重新构造所有残余弧的rank hull和位置允许域；首位和当前末项出弧精确重价。固定原价，不重复收取已固定贡献；剩余规模 m 的一次重建 O(m² n log k + m³)，默认只尝试一次半程重建。

### 8.1 小规模严格验证

同一112个独立小题，分别 μ=1、14，所有预算几何可行排列检查 C=C_chain+Σrho_i、前缀账单LB、整数线性上界（真实 T[G/H−R/500000−C/B] 的上取整）与两份强制指派。随机正负rank价、非负前驱价。最终虚点弧一并核验。

| 模型 | Runs | 枚举排列 | 可行 | 前缀/终点整数检查 | 失败 |
|---|---:|---:|---:|---:|---:|
| ChainRank根矩阵 | 224 | 1,479,424 | 234,354 | 2,310,418 | 0 |
| ChainRank每合法前缀全重建 | 224 | 1,479,424 | 234,354 | 3,917,774 | 0 |

记录 chain_rank_checks/results.csv、chain_rank_checks/conditional.csv。相同实例多预算乘子不是224个独立输入。

### 8.2 开发根界诊断

13个链数≤32开发题，用同一4.12秒 mixed baseline witness 作为固定 H/μ 锚（距预算小于2.5%则μ=8，否则1），固定CPU2串行、内限2.4秒、地址空间256MiB。两模型12题均正常；DS-11 合计质量与收益为0，H=0无法锚定，两模型均返回3且不声称上界。实际 primal 输出0分合法。此为非盲测根界实验。

| 根模型 | 12题平均 UB−witness |
|---|---:|
| pure chain E（第三链独立最小） | 4.088439 |
| 加 rank窗区间 hull | 3.825008 |
| 加 rank双指派价 | 3.188938 |
| 原 mass-only双指派 | 3.380944 |

ChainRank 平均强0.192006，但仅3胜8负1平，由DS-06最大贡献（39.774964→36.120564，−3.654400）；不能声称普遍优越。interval hull 平均缩小0.263431，rank价再缩小0.636070。链rank最长构建2.3275s，12对照总时钟均<2.36s。逐题 chain_rank_bounds.csv。

### 8.3 实际构造开发诊断

13个 k≤32开发例，从题面构造（不读历史解），CPU3固定、ulimit-v 262144、timeout4.3秒、内部4.12参数(cap4.04)、种子15076213。13/13合法、ret0、零超时；6/13改善自有 scaffold。合计 direct 349.753698 vs mixed baseline371.652388，净−21.898690。新 rank价相对无价根上界平均缩小0.605449分，实际明显失败。逐题 chain_rank_dev/results.csv。已有baseline机时不完全严格配对，因此是开发对照而非正式盲测。

4题 mode2 条件重建补测：D1-03 +0.143121，D1-13 平，DS06 −0.091925，DS07 平，相对mode0合计+0.051196。均合法ret0，log-bound reduction .000286–.004125，重建各1次。D1-03训练时钟仍有差异，不将微小改变全部归重建。记录 chain_rank_cond_dev/results.csv。无理由追加盲测。

## 9. 真正下一步

Rank hull是更强的弧条件上界，现有direct primal依然无法匹配高分基线。应把这个结构放入更强的排列级搜索，针对少链且账单强耦合的题，不继续微调直接greedy。

两个仅理论提议：①用分段线性秩势 π_i(t)=a_i t+Σb_ik max(0,t−τ_k)，在两任务价格共同仿射的区间最大化线性−凸 hull，最优由 slope crossing/端点产生，价仍抵消；②仅对当前最优匹配/低约化损失弧精确做离散min-plus卷积替换 hull LB，单弧O(n²)，仅O(n)条弧则O(n³)，其它弧仍保留安全 hull。先审计 hull 与精确离散 gap 是否足够，不盲目全图展开。

截至本轮不从 bound 收紧推断官方赛分提升。
