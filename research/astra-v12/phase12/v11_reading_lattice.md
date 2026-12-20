# V11 第三分支（lattice）逐行阅读记录与新工作交叉核查

阅读范围：用户原始 `old/Astra_V11.cpp` 中 ASTRA_PART==3 的第2216–4243行，逐块完整阅读，不修改源码。此分支是独立实验程序，不包含完整908分提交。

## 1. 公共层、链覆盖与前后向统一表示（2216–2524）

- 输入解析器固定点整数、精确读 EOF；输出验证 `eval` 严查排列、Lo/Hi、转移闭包前驱、真实账单与收益风险。
- `Sol::beats` 在至少一方超预算时优先账单更低；两方均预算可行时比较原 log objective。 `keep` 同时维护最好分 `ans` 与最小账单 `backup`。
- `Cover::build` 在原直接前驱边上做增广匹配形成路径链覆盖，最大16条链，每条最多121任务。链进度 `Cut` 为16个 uint8_t 计数，哈希固定整数乘混合；该向量唯一决定已访集合。
- `Oriented::setup` 将前向/反向统一：反向交换输出/输入单价角色、颠倒每链次序与位置窗、跨链 need 前驱改为 post 后继，从而用同一推进更新原账单关系。
- `prior(x,y)` 以传播窗相对顺序和传递闭包禁止倒序；`contact` 检查相邻位置可达与同链连续。`allowed` 检查当前切点的实际 rank 和跨链前驱计数。
- `Schedule` 的每项收费由 base[x]+Σ debit[x,nextHead(chain)] 组成。 `compile` 预计算一个任务推进时对其它链头收费的 O(1) 差量；每条候选一步的评分不必重新求所有 pair 代价。

## 2. 链对投影、输运一致性、机会场（2525–2842）

### 2.1 账单投影（`Potential::cost`）

对每对链 a,b，从尾端动态规划两序列账单；状态(i,j) 表示两个推进计数。若先走 x 则账单增加 out[x] * 另一链尚未执行的全部输入价格，反向角色对称。允许方向由 `prior` 限制。将转移费用减去 DP 最优值差记为 `tau[x][y]`，即非负投影转移 regret。 `fixed` 包含 C0、所有同链费用及每链对的最小费用。

**交叉核查：V12 的 chain_pair_budget.hpp / chain_regret_arc.hpp 所用链对账单分解与转移 regret 的基本概念并非全新。** V11 已有类似的浮点投影代价。V12 的新价值在于原始 I64 账单单位而非 float 价格、投影 rank 范围判断（实际投影位置可处在 [投影rank, 投影rank+outside]）、精确剩余账单状态及严格小规模核验；不能反过来把旧概念归为本轮独创。

### 2.2 第三链进度的 transport bucket（2538起）

每个任务 x、每条其它链 c 按进度分为 G=8 个组，维护 phi 桶价、mass 与 rhs。相邻 x→y 的每条第三链必须有相同进度，`transfer` 在 x,y 允许桶交集中选择使 phi_x+phi_y 最小的组；若 c 是 x 自身链则进度被 x 推进一步，若 c 是 y 链则等于 y 当前 rank；两端平均计价避免全量重复。真实 cut 中的 `half(x,q)` 使用任务实际各链计数桶价的一半。

`adjust(epoch)` 将投影所得相邻联合流量回填 rhs，并和实际/预测的进度 mass 对比，做经验梯度更新、平滑、截断。 `prepare` 还有根据前一轮链进度均值/方差的一致性惩罚。这是已经探索过的**第三链局部进度事件价格对齐**，不同于对全局实际位置 t_i（=所有链计数之和）施加秩 bucket 同步，也未在一个局部 mode 中强制 Σprogress=t。

### 2.3 收益投影和硬/软 potential

`Potential::project<Hard,Store>` 在每对链进度格上反向动态规划，计相邻奖励的正部 bonus、账单 regret tau、进度桶 phi。相邻同链奖励按 1/(m-1) 分配，跨链奖励全量；soft 模式用 log-sum-exp，Hard 取 max。 Store 时将格点值差分传入 charge 表。`relax` 对投影内下一接点作软/硬选择。软模式正向加法传播路径流量，统计每任务在其它链上的计数均值、方差和相邻出入供需。

`build` 多次迭代拟合 left/right 端点价与进度 phi，最后得到压缩的起始 `cold` 场。 `endpoint` 将收益 risk 标量和收取的端点价格合并。可选 `exact`/hard diagnostic 是在同一投影价族做硬 max 的浮点诊断，**并非全整数向外舍入的全局最优性证明**。 `bridge` 特别补当前 cut 的真实外出边（格投影只计未来内部接触，不能把已结束端点重复当作收益）。

## 3. 已有缺口审计与可选 assignment（2843–3019）

`Statement::inspect` 以已验证候选计算 root relax 与真实线性化目标的差，分解为：

- gridLoss：各 pair 投影最优值与实际投影路径差；
- ghost：投影奖励中并不是真实相邻的幻影接触；
- degree：实际接触的端点价不足导致正部/非负截断差；
- transport：第三链 mode 极小价与实际进度桶价的差；
- ends：虚点起终边收尾修正；
- nonlinear：切线 gap。

因此 V12 `AstraDualAudit` 的“沿真实见证逐项审计松弛差距”属于延续此思想，在**双指派强制环与累计模式**这个新模型上做精确归因，而非本轮首次发明 gap accounting。

关键的 **旧 `Assignment`（2899行起）**：

1. `energy(a,b,share)` 用前向 DP 计算最小已走 regret，从原后向 tau 形成对称 potential：
   `regret = max(0, tau + share*(prefixCost_before-prefixCost_after))`。
   share 默认 .50。真实路径中的势差 telescopes（此处 float 数值）。
2. `bridge(x,y)`：
   - 对 x 自己所在链，在 y 端使用 x 推进一步的进度；
   - 对 y 自己所在链，在 x 端使用 y 下一项的进度；
   - 对任意第三链，从两任务可用计数区间交集中求 `min_t(regret[x][t]+regret[y][t])`；
   - 全量合计乘 .5，因每任务有两个相邻弧。
3. `prices` 将上述 paired regret 弧费与相邻收益/风险合成 market；软行列 balancing（sink 参数、temperature）得 u/v，对所有行重新 max 后可打印浮点诊断界。
4. `install` 按 assignment 权重将新的费用和双侧价格混入 `cold` 场。

**正式默认 Options.assignment=0，未启用这个可选分支**，最终编译器还通过 FINAL_BUILD 禁止临时选项注入。它并非主 V11 lattice 提分的实际默认部分。不过这条研究路径已经写进用户源码，不能重复当作新创成果。V12 chain_regret_arc 的相邻第三链联合 regret 下界具有直接前身；V12 rank_resource 的下凸包资源分配加入此前未使用的全局 Σq=t，是实质新理论。旧代码的可选 assignment 有条件跳过低价值弧的 tax 计算，只能放宽 bound，用 float 而非严格整数。

## 4. 反向采样学习和有界层搜索（3020–3648）

- `Forest` 从实际展开的每层抽样 cut，再沿 trace 采集共享前驱森林，单层 cap336；每个节点有质量 mass 和父节点。不是外部完整解样本。
- `Calibration` 从反向采样森林，映射为另一方向的 cut/前驱奖励，拟合每任务、末项差值、两链表面值。使用 eligibility traces 和多步残差平方梯度；结果差分写入 `Schedule` 收费/gain。另对反向样本里常见物理接触加 cut 边界差，保留路径倾向。
- `Support` 按深度对每链进度分布作局部左右核平滑、均值方差惩罚，产生 admission heuristic；可选 cluster 为 separated max-of-cones interpolation。 `Sticky` 收集相邻层有支持的 unit transitions，作为优先强制保留候选。
- `Explore::State` 保存 cut、每链头、两个末项与两个 scalar value、每链 toll、下一截止、谱系与 sticky mask。候选按各链头生成、验证窗与依赖。 `vectors` 使用可选 AVX512/AVX2 成批算16候选，运行时检测CPU；也有纯标量实现。
- 每个相同 cut 的候选只留两个 Choice（按 heuristic key 选，不等于保持每个末项/全部 Pareto 标签）。动态截断由过去层门槛趋势、预测接触收益、未来时钟剩余估计。设备带宽、time gating、重复谱系惩罚与 sticky 提升均改变启发式覆盖。
- `forecast` 估计下一步；strength2 时 `two` 实际查询一步后的两个最高邻居再预见。故简单“加两步风险前瞻”已存在于旧算法；但 V12 的双指派两步条件损失使用了不同信息。
- `finish` 从完整 trace 恢复排列再严格 `keep`。中间 scalar key 没有完整硬预算状态，预算保证只在最终 eval；若不可行，记账单更便宜候选。有限层宽、每 cut 两标签不构成全图证明。

## 5. 受限整图、电势投影、闭包及自适应切线（3649–4115）

- `Ledger` 保存每深度最多1520 cut，hash 查找。取正反方向采样森林支持 cut 映射到同一坐标。
- `Dual::compute` 对保留 cut 显式连接每条 unit transition，边带实际累计 token * 输入费（非 projection surrogate），并按入边末项计算相邻 gain/risk 的标量 DP。上限1,780,000 edges；不满足时间或图连通性会停止。
- 非 close 模式做正/反 inside-outside DP：每条边内部最佳前缀与外部最佳后缀，得到通过个别 cut 的全图（仅本受限 Ledger）条件分数，保留接近最优的 core cut，供 `project`、`twist`、`expand` 使用。
- `project` 将条件值投影到各深度各链进度的 max envelope，再用 slope falloff 平滑；将高值 cut 挂到 sticky network。`twist` 将高值 core cut 两两链坐标投影成表面，给 base/debit 加表面差分。
- `expand` 在锚点周围增加单链进度±1，以及少量双链 square 变化。并非严格完整理想格；后续连接逐边核查。
- `close` 可选正反森林轨迹的逐分量 min/max（理想集合交并闭包）。默认 meet=0，研究表已另有紧预算分支真实使用交并。
- 关闭图 `Dual::compute(close=true)` 会取每末边路径、严格 eval，再根据实际平均 gain 更新切点，复用边表重新DP，最多 tangent=5次。 `Ledger::solve` 是以 cut×last-chain 为状态的另一种标量DP。
- 这些“全图”仅指采集的受限状态集合。缺少捍卫被截断状态的上界，因此不能将其最优值当全局最优。对固定切点找到标量最优也不保证非线性全局最优，V11研究记录已有反例。
- `rescue` 最早 deadline 选择跨链/任意可用任务，并以费用关系打破并列；它是几何可行救援，不能保证预算可行。

## 6. 正式调度（4116–4243）

`search` 构造一份 chain cover，正反交替 passes（默认5）搜索；每一方向首次建立 Potential，时间 reserve 保证后续阶段。 每次可用上一方向 forest 校准；到中后期用 Ledger inside/outside 投影。每阶段根据实际候选平均 gain 适应标量切点。保留最后约0.26秒处理 Ledger（根据实际剩余时间缩放）。`Options.assignment=0`、`clusters=0`、`meet=0` 正式默认不启用可选研究功能。时限内若无 valid 解执行 rescue，最终 writeBest 严格验证。内存通过固定 cap、只存两层 beam、紧凑16 byte cut 与 trace 等控制，但仍依赖宽度、图大小和设备实际内存。

## 7. 给 V12 的直接含义

必须避免重复：

- 链对账单 regret、相邻任务共用第三链进度、软双侧 assignment 价格已有明确代码。
- 反向局部轨迹校准、inside/outside 剖分、按条件图边评分、多层动态束、两步预见、理想交并也已有。
- 新研究与旧工作重合的部分应作严格工程/模型加强，不宣传成首次发现。

真正新增、可继续的结构：

- 用精确整数指派灵敏度和最短交替环作为条件分支上界，而不是旧 soft row/column 价；
- 真实秩分桶与槽位指派严格抵消，尤其由 chain regret 的 **Σprogress=t 全局和约束**生成 rank-dependent arc cost；
- 下凸包+斜率资源分配，把任意非凸独立 regret 表的联合秩条件优化变成多项式安全下界；此前 bridge 对第三链各自独立最小，无合计 rank；
- 对已访前缀全体残余弧累计区间重建、链对条件账单与非线性 Pareto 标签严格验证；
- 以独立工具测根界与实际分数，严格分开安全上界、受限搜索最优和原问题全局最优。

以上是逐行阅读后确认的区别。V12 若进一步使用旧 optional assignment 的对称化前向势，需要保留其势差 telescoping 的整数证明，不直接沿用 float 的“hard”诊断作为证书。
