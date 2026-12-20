# Astra_V11.cpp 第四分支（tight）源码完整阅读

范围：old/Astra_V11.cpp 第 4244–5972 行，ASTRA_PART=4，从 namespace routing 一直到 main 和 #endif。源文件未修改。以下按读取顺序恢复，而不是只引用旧研究记录。

## 1. 输入、见证、方向

- 全局任务 n<=500，整数千倍质量/增益 G、风险 R，账单整数。固定账单是 initial*Σinput price + Σoutput amount*output unit cost。
- `Sol::util()` 使用 log(Q+G)−bill/B−2e−6 R。若至少两项且 Q+G=0，记近似负无穷。 `beats` 在至少一方超预算时比较账单（预算可行必优于超预算），两方预算可行才比较真 log 分数（浮点容差1e−13）。
- `eval` 逐项确保完整无重、合法窗、transitive preds；逐步累计 token*fee，邻奖惩从虚点 n 起。 `keep` 同时保存最低费用 backup 和最高可行评价 ans；`writeBest` 独立复算后仅输出预算内路线。
- `AstraTextReader` 用64KiB缓冲严格读取完整数字 token，三位小数，范围核验；拒绝重复/自环前驱，拓扑累计祖先、反拓扑累计后继并收紧 Lo/Hi。优先保留合法性证据。reader.seed 可读附加热启动序列，但本分支 main 使用 read.finish()，不读外部见证。
- 反向 Wave 将任务的 output/input price 对调，同时窗口 t→n−1−t，反前驱，并在 offer/finish 反转恢复原路径。因此成对账单恒等保持，弧奖惩用 arc[j][i]。

## 2. Model：连续 Smith 曲线、随机场定价和种子

`slots::Model` 使用512维 Mask、任务按 deadline 和 Smith ratio 排序。归一化质量 m_i=0.5(tok_i/t̄+fee_i/f̄)、skew k_i=0.5(tok_i/t̄−fee_i/f̄)，沿 Smith 序建立累计 start/cumul 及积分 integ。 `H(t)` 是分段二次积分， `loss(i,s)` 计算与 Smith 最佳位置的连续代价差，截断为非负浮点。 `grid[t][i]` 储整数曝光格点费，`charge` 线性插值；`pen[t][i]` 用 Smith 累计起点 start[t] 近似真实 rank t 费用。D 为 log 切点尺度（默认 Q+.92∑行最大 gain），scale=2 t̄ f̄ D/B。**连续近似及插值主要用于排序，不能当严格账单或安全上界。**

`pairTable` 另外构造两任务相邻压块的行列式费用：distance(x)=Σ|flip(x,job)| 可按 Smith 序前缀和加二分计算；seg(i,j)=max(0,distance(i)+distance(j)−distance(i+j)−flip(i,j))，chargePair 乘 .25*D/B。当 fieldShare>0 以部分弧费替换 unary 近似；truePrice 还允许 chargeShare 重分配。代码注释有压块下界动机，但本分支不把整张 seg 浮点收费直接当证书。main 默认 fieldShare=0,chargeShare=0，相关模块实际默认关闭。

arcValue(i,j)=g−rho D r，并禁止同任务、相邻窗无交、逆前驱或必须有硬中间任务的弧。tauBase 从行最佳候选与第5候选 gap 中位数推。active[t] 保存窗口允许的任务。

`gate`：当前剩余任务中，按 deadline 扫描第一个饱和 deadline，若其 t+k=Hi 则当前选择必须在这组内。这是剩余区间匹配必要限制/在当前可行区间匹配前提下可保留窗口匹配性；它不保证所有前驱+预算可行。5种 seed 试按 Smith 排名、pen 的位移差、紧窗项等优先级合法填充；dead end 返回，完成经 eval。

`matrix/fb/solveField`：
- 全 n 槽时间链 Gibbs 模型，任务可重复。弧核 exp((arcValue−top)/tau)，节点核 exp(−eta*(pen−minPen)/tau+price_i/tau)。前后向在每层归一化防下溢，得到每项出现期望 occ_i、近似 expBill、后续仍出现的累计边际 late[t][i]。
- dual objective=log Z(price)−Σprice_i/tau，梯度 occ−1。初始化任务价 −tau log(节点总活动量)，pairPrior 对相邻槽重叠边际和虚首尾做14次交替行列归一化，提供静态端点价格。
- 7历史 L-BFGS 式双循环、按 log(occ)/(occ−1) 对角预条件、回退步长，fit=Σ|occ−1|/n。fit 小于.0002或迭代/时间截断。保留见过最好的近似 dual，最后一轮 fb 填 u 和 late。权重截断、重复访问松弛、近似费用等使其仅为引导。
- 反向模式同理。实际 main 14迭代，每 trial 温度 .78/.64/1.0 循环，最多20轮。

## 3. Wave：真实预算账单、合法前缀、近似排序

### 预算 paid 的严格性

完整路由可用 Smith 最便宜两方向费用作常量。若 u 在 v 前，额外费 w=max(0,−flip(a_u,a_v))，其中 flip(a,b)=b.tok*a.fee−a.tok*b.fee。Smith 序同时实现每对最低方向。已由前驱固定且必须支付的 w 预先加进 mandatory，并在逐项收费表中置零，避免重复支付。

`obligations` 用 bitmask 的8bit 分块构建查表 table[j,byte,mask]，对每项 u 和剩余 v 汇总非强制逆序成本。owed=B−smith−mandatory；`spend(j,rem)` 一步支付选 j 在所有未选项前的额外费用；由于 w 非负，若 paid>owed 则所有补全超预算，可以严格排除。全部任务选完后 bill=smith+mandatory+paid。这个预算公式不是启发式，与原真实账单一致。反向 a 的变换保持公式。Lo/Hi 推出的额外硬前驱未全部计入 mandatory，会弱化下界但不破坏安全。字节表最大约 500*63*256*8=64.5MB。

`Route` 存 rem（deadline 顺序的512bit 剩余掩码）、hash、last、trace、已付 exact paid、lossDone、连续曝光 s、近似 score 和边际机会 h。合法候选：窗口活动、剩余、前驱不在 rem、deadline 饱和门、spend 不超 owed。每层候选表按 arcWeight(last,j)+target[j]，只取 kth、高 Smith 方向少量补候选、若空则从剩余表找可行候选。该截断不是安全排除，可能漏可行路径。

近似排分还含：
- future、压力（从 Gibbs late 与 pen 推出的“留到以后”近似负担），byte 表快速求 pressure(rem)；
- 可选 forecast 16格曝光偏差反向传播，通过 Gibbs 后续概率、discount、截断权重估未来费用偏移；默认 m->mix=0，实际不使用此预测表。
- pressureCost 以已付预算份额 vs 已走位置份额，惩罚太快或不均匀支付。不是严格安全界，只是排序。
- 可选 buildCliff 端点若干最优替代弧损失，更新 h 中 out/in opportunity；main 默认 strength=0，实际关闭。
- lossMix、anchor、absorb 等曝光补偿，默认多数关闭；jitter 默认0。
- `prepareFlow` 积分所有相邻槽 Gibbs 边际，包括虚首尾；以 cooling=1.6幂及6轮 Sinkhorn 归一化近似 doubly stochastic，再删 <minimum 的质量，保留 eps=.01。 `rowCondition/colCondition/copyFlow` 维护剩余行/列流量，删除尾出行与新任务入列，用边际 log 表估计剩余匹配机会。与精确 Hungarian alternation 不同，截断流量和 log 近似不能作为安全机会损失。
- nextFields 保存每项最有影响的4个后继概率，continuation 根据其是否已不可用产生近似惩罚（prediction=.65）。

`filter` 用 Zobrist hash 结合末任务去重，保留排名最好的有限 beam；不是精确 (G,R,C) Pareto 去重，可能丢不同资源组合，也有随机哈希碰撞。extend 更新状态和回溯 trace。第 t 层收集到 Pool 检查点。完整波束结束 finish 对所有末层路线真实 eval，更新见证、峰分、预算偏差。主循环按每轮耗时动态限制 width，候选 kth=20，初 width=min(970,240+165 trial)，不是全树；失败会改变 eta，不保证得到任何路线（通常 seed/前波束提供）。

`calibrate/observed` 是另一套收益风险协方差切点自校正（按 soft row Gibbs 解固定点并更新敏感度）；源码实现但本 main 没有调用，不能算本次 tight 实际运行改动。

## 4. Pool：交并闭包的稀疏受限图

目的不是继续局部交织字符串，而是复用多次前向/反向 Wave 生成的前缀集合，重新连接合法一步差。数据结构：
- 每层 nodes[t] 存已访集合 Zobrist 哈希；`Anchor` 存真实 bitset/hash；shape Node 含入弧区间[a,b)、集合总 token；Transition 含来源结点、最后新增任务、真实一步费用 source.tok*fee。
- labels 依附于**入弧**，因为后缀邻接收益依赖最后任务，而不只前缀集合。

`harvest` 从一条走满 n 的 trace 提取首个完成轨迹（反向复原），最多12条，允许账单超 B 但要求拓扑窗口合法。
`retain` 反向统计每个 trace 节点后代最长生存层 life，在 stride 层（main 默认6）选每波若干有生命的 anchor（stake默认4），反向从补集映射回原前缀。全部 hash/实际 bitset 同步。
`fillProjection` 对相邻 stride 的包含锚 A⊆B，枚举其差集 d<=stride 的所有前驱封闭子集，构造中间层哈希，标记 selected[pos][task]。若不兼容锚区、超过990000结点、超时即放弃；每区只在锚差集合范围内展开。
`lattice` 对成对完整轨迹 A_i,B_j，并扫描 lag=-11..11 共23种相对偏移：任务第一次出现进入 union，第二次进入 intersection。前驱闭集合对交/并闭合；每步其中一个集合增加一个元素，哈希异或对应 salt。额外检查必须已过期的任务包含、未开放任务未入集。产生额外前缀节点，最大260000原始生成，超时截断。
`assemble` 将各层 hash 排序 unique，再从相邻层 hash 异或 salt 反找前驱集合。仅 selected[t][i] 且 Lo<=t<=Hi 的任务可作下一边；用真实 bitset 检查 i 未在前缀、preds[i] 已包含。若 hash 相同而重建真实集合不同，拒绝冲突弧（可能少节点，不会产生假合法补全）。真实一步费用按集合 token；节点保留所有实际可连接入弧，不必依赖某次 beam 是否走过这条边。内存/时间上限（节点1.3m、弧1.8m、单层H/3等）限制；源根到全访 sink 不可达则放弃。

这是一张**采样、锚差枚举和交并闭包生成的受限决策图**。非完整的所有前驱封闭集。selected 过滤和资源截断也限制图。后续任何图内最优均不能直接称全局最优。

## 5. Pool 上界、安全过滤与 Pareto 搜索

`path(D,mu)`：正向 DP 按 incoming edge label 传播线性权 g−D*rho*r−D*mu*e.cost/B，选择图上最大标量路径；真实 eval，keep 只按原非线性及预算比较。最多15次不同预算乘子，按过预算主题更新上下 bracket，以两条最大路径收益成本交点或二分选择 multiplier。它不会覆盖所有非线性最优标签；旧四任务反例仍适用。

`certified(p,end)` 使用严格整数 scale=1e12。H=当前真实 incumbent 的 Q+G；mult 向整数化并约束 eta>=1。收益向上、费用惩罚向下舍入。真实严格改进路径，在对数切线和硬预算松弛后标量必须 >当前 true incumbent 对应向下阈值 L（固定账单单独计）。前向 f 求最优入弧标量，后向 b 只沿有机会 >L 的条件传播，f+b<=L 的弧严格不可能属于当前改进路径。过滤时图缩小、见证单调改善，所以此前严格安全过滤仍有效。capScore 将 log gap 换回浮点诊断分数，仅诊断使用，整数判定本身才是严格条件。此证书范围仍是已保存图，不是所有真实路线。

`trim` 和 `envelope`：浮点 continuation 阈值过滤、bill vs gain−linear risk 二维前沿，cap points 及抽样保留；具有启发式截断且可能丢非线性必要标签。当前 optimize 没调用，不应计入实测算法或当精确证明。

`fullSearch` 是实际调用的图内精确多标签：
1. 使用当前 witness H 并严格 L，反向计算每个入弧的后缀最小/最大 gain、最小账单、线性切线上界 top。它们可来自不同后缀，但作为独立安全区间/界有效。
2. 正向维护完整整数标签 (bill,gain,risk,prev,node)。用 prefix bill+必要后缀 cheap+fixedBill>B 剪枝；用整数切线前值+后缀 top <= L 剪枝。
3. 对同入弧标签 A,Z，若 A.bill<=Z.bill，则共享后缀且预算不弱。由 log(x/y)>= (x−y)/x，当 G_A>=G_Z 取允许后缀最大 gain，当 G_A<G_Z 取最小 gain，形成最坏下界。代码在 int128 比较 500000*B*(G_A−G_Z) >= X_A*[500000*(C_A−C_Z)+B*(R_A−R_Z)]，则 A 支配 Z。正负 gain 差都处理，无须假设固定边际收益。若 X_A<=0 不判定；数值不确定保标签。
4. 按 bill 排序，比较保留标签；没有启发式宽度丢标签，但有 maxPts=1.35m、单节点提案>32000、图弧>210000 等**退出而非完整完成**的保护，以及超时退出。只有函数返回 true 且图完整处理时，可证明已留图中无严格更优解；全局仍需要遗漏状态界。

## 6. 实际主流程和参数

main 读取完整实例，pairTable、正/逆 seed，Pool setup。默认 mode1206→eta=12、barrier=.6；若 flat 或 Smith/B<.9，relaxed 模式 eta=1、barrier=0。预留终末 Pool 时间约 .25s（relaxed）或 .448s。每波交替方向、训练定价、按剩余秒动态取 width、运行并把部分路径/完整轨迹投影给 Pool；据峰值实际费用相对 Smith slack 占比调整 eta。最多20次，主动软截止。结束释放 budget table 和 forecast 内存，再对 Pool 构图、线性预算扫与 certified/fullSearch 优化，最后 writeBest 真实复核。

默认实测代码的 active 核心：Gibbs time field + 运输流近似 + 真实 pair-inversion 硬预算的 wave，稀疏 anchor图及跨轨迹交并闭包，最后严格整数受限图过滤→完整 Pareto（如果时间和资源允许）。连续费用、熵近似、束剪切、hash/锚采样均非全局安全边界。总分改进不能仅凭受限图 capScore/完成标记外推。

## 7. 与 V12 方向的关系、避免重复

- 已有精确预算 inversion 分解不是新突破；本轮 chain-pair DP 的 LB 针对跨链投影，强于仅把硬前驱 inversion 预付，是新独立数学界；regret arc 可把付费分解直接进入精确指派机会成本。
- V11 已实现 label 的非线性安全支配及图内整数切线过滤，不能重复宣传为全新。V12 的机会成本来自两个**精确**残余匹配，区别于 V11 近似熵流、residual row/col log；全局 arbitrary arc B&B 与 V11 受限图也不同，但独立压力试验未显示可扩展优势。
- 完整阅读发现不少可选/旧实现函数实际默认关闭或未调用；对照时应按 main 实际运行分支而非文件中全部能力报告。此报告是源码审读，不是重新计时或变更算法。
