# 前后 Bellman 对称链遗憾：严格费用与弧机会成本

源码 chain_regret_sym.hpp，在原 chain-pair suffix regret 核上增加前向 DP 并重建弧矩阵；不改变冻结候选或旧程序。接口继承 RegretArcModel，故 rank hull 可直接使用，但单位改变：弧收费必须除以 4B（原 suffix 弧除以 2B）。第二构造器接收原始 suffix RegretArcModel 以复用其已建表，不能把已经对称化的实例再当原表输入。

## 1. 对称费用恒等式

每对链 a,b 的投影状态 (u,v)，允许动作及费用与原 chain_pair_budget.hpp 相同。转移 i∈a 的费用 c=o_i P_b[v]，每跨链任务对只在先出现的一端收费。后向最优 D(s) 满足 D(s)≤c+D(s')，原遗憾 d^−=c+D(s')−D(s)≥0，沿真实投影总和等于 actual pair cost−D(root)。

另构造从 root 到状态 s 的前向最优 F(s)。可以只沿后向 D 有限且原转移动作合法的边传播：若 D(s) 有限，任何合法 root→s 的路径可接 s→end 的有限后缀，所以路径每个状态都 co-reachable；删除无法到终的边不改变 F(s)。F(root)=0，F(end)=D(root)。

同一允许边 s→s' 的前向遗憾 d^+=F(s)+c−F(s')≥0（Bellman 最小式）。若 F(s) 或 F(s') 无穷，该边不可能出现在真实投影，可额外禁掉。沿真实投影 d^+ 同样 telescoping 为 actual pair cost−F(end)。因此取

    d_sym = d^- + d^+
    δ_i(sym) = Σ_{b≠lane(i)} d_sym,i^b(v_b),

得到严格非负整数，任何真实全排列均有

    Σ_i δ_i(sym) = 2(C−LB).

此式不是将两个下界重复计入账单；恰好保留两倍同一 regret，后续按两倍单位计价。

## 2. 弧局部界和真实预算

异链真实相邻 i→j：互链进度固定为 offset_j 与 offset_i+1，直接取两端对称 regret；第三链共享同一进度 v，逐链取 min_v(d_sym,i^b(v)+d_sym,j^b(v))。同链真实邻接必须相邻 offset，第三链亦共享 v。虚首/尾端第三链进度全0或全len，端点遗憾精确。只取双向实际可达的 pair 转移，可额外排除无可行组合弧。

E_sym(i,j) ≤ δ_i(sym)+δ_j(sym)。每任务在虚点闭环被统计两次，故
    Σ_t E_sym(P_t,P_{t+1}) ≤ 2 Σ_i δ_i(sym) = 4(C−LB).

切线 H>0，μ=M*η，η≥1，整数权
    w_sym=ceil(T*g/H)−T*r/500000−floor((T/M)*μ*E_sym/(4B)),
    cn=(T/M)*(μ−M)−floor((T/M)*μ*LB/B).
真实合法路径的整数弧权和+cn 严格向上包住
    T*(G/H−R/500000−η*C/B+η−1).
因此最大弧指派给原非线性目标安全上界，前缀真实补全的任一真实相邻边可用 exact δ_sym_i+δ_sym_j 替代松弛弧费用。切忌忘记分母4或再叠加原 suffix 账单；原 suffix 界与新对称界各自有效，安全做法取两者 min。

对称 regret 在同一 pair state ≥旧 suffix regret，且可用状态子集更少；但是账单收费分母从2变4，最终两种界没有普遍支配关系。必要时可连续混合前/后 Bellman slack（权重和1），不重复计费。

## 3. 为什么自由排序也可能改善

全窗、无前驱、所有链 singleton 时，令 det(i,b)=o_i p_b−o_b p_i，逆序额外费 Δ_ij=max(0,det(i,j))。旧后向遗憾把 pair 额外费全支付在较早任务；若第三项 b 在 i,j 之前，两个端点关于 b 的旧 regret 都为0，独立局部 min 往往抹平三任务方向冲突。

在前向 Bellman slack 中，单 singleton pair 的超出最小费被付于较晚端。两者合并时每个真实 pair 都把 Δ 赋给两端各一次。对于相邻 i→j，互链两项贡献2Δ_ij；第三任务若在两端之后支付 Δ_ib+Δ_jb，若在两端之前支付 Δ_bi+Δ_bj。两方向最小值可写为三角差。故
    E_sym(i,j) = 2Δ_ij
      + (1/2)Σ_{b≠i,j}(|det(i,b)|+|det(j,b)|−|det(i,b)+det(j,b)|).
由于 det 线性，最后项 = 块合并的三角不等式差，与 V11 pair-block 下界的思想相关，但不声称数值等同 seg 或普遍更强。本推导推广到任意长链、有前驱、窗口的 Bellman regret。

## 4. 复杂度

所有 pair DP 格数 Σ_{a<b}(len_a+1)(len_b+1)=O(n²)（k≤n）；额外前向 F 一对一对构造，时间 O(n²)，峰值单表 O(n²)，不需要永久保存 F。双向 regret 表总长度 O(n²)。静态弧 E 需每对 (i,j) 扫第三链全部允许进度，至多 O(n)，全部 O(n³)。rank hull 可复用对称的 regret 表，构造复杂度见 chain_rank_theory.md。根 Hungarian O(n³)。前缀真实 δ_sym 计算 O(k)，前缀账单必要 LB 仍可用原 Prefix::next（其增量是原 suffix regret，**不是**对称 regret）；最终原真实完整账单必须独立检查。精确原问题仍指数。

## 5. 独立小规模验证

命令：
    taskset -c 0,1 g++ -O3 -std=c++17 phase12/chain_regret_sym_check.cpp -o phase12/bin/chain_regret_sym_check
    taskset -c 0,1 phase12/bin/chain_regret_sym_check 560

复用原 suffix 核验证的固定560随机例（不是盲测），同 μ/M ∈ {1,1.234567,2,14,100,1000}。除前向+后向公式互核外，独立递归枚举每个 pair 到任意投影秩的所有合法前缀，计算 F 的逐状态真值；验证 sym 转移当且仅当原 suffix 有限、两端 forward 有限，并检查整数恒等式。全排列再核对真实路线的 regret 总和精确2倍、弧 E≤端点、总 E≤4倍预算额外费、对称 rank hull 不小于 base 且不超过真实 rank regret、任意所测试乘子的向外舍入 int128 不等式。

实际 PASS（chain_regret_sym_check.log/csv）：
- 560题，3,698,560全排列、221,664前驱窗合法、119,260预算合法。
- 10,017原 pair DP 格、9,968旧允许转移、9,348对称允许转移与独立前缀穷举一致。
- 1,717,094真实 task步骤、1,938,758真实弧与对称rank检查。
- 1,329,984同时验证原/对称整数舍入条件，3,360套根匹配，零权范围拒绝。
- 830个无约束 singleton 弧三角公式精确成立。

同一组乘子各取最紧根界，逐题平均上界−实际最优（全排列长双精度排名，整数舍入单独严格）：

| 组 | 题数 | gain-only+chainLB | suffix arc | sym arc | min(suffix,sym) |
|---|---:|---:|---:|---:|---:|
| all |560|1.965080|1.437889|1.337018|1.330735|
| single chain |160|.741289|.741289|.741289|.741289|
| 2–3 chains |298|1.994520|1.364276|1.294202|1.289124|
| 4+ chains |102|3.798741|2.745660|2.396584|2.376926|
| singleton chain per job |59|2.446971|1.483481|1.214557|1.197953|

对称界147/560严格优于原suffix，62题较弱，无普遍支配。此为上界诊断，不是求解器实际得分或官方预测。开发大题补充结果见 chain_regret_sym_dev.csv/log（若实际完成）。


## 6. 普通规模开发根界诊断（35题）

用全部现有 phase12/dev/inputs 35 题、对应本轮 dev_baseline/r1 合法见证，仅用于 H 和 gap（未送入任何待比较的正式求解器）。相同 μ/M={1,2,5,14,50} 各自取最佳界。两个 CPU0–1 worker，仅离线界诊断，共约6.87墙钟秒，不属于正式4.3s/单线程得分对照。每个实例内部模型单线程。全部35题成功，无系数拒证/超时。

| 组 | 题数 | gain-only+chainLB gap | suffix gap | symmetric gap |
|---|---:|---:|---:|---:|
| all |35|3.617972|3.324007|2.554124|
| 2–16 chains |10|3.756135|2.896125|2.536799|
| 17+ chains |25|3.562707|3.495160|2.561054|
| n>=250 |27|3.822865|3.734672|2.943320|

29题对称严格更紧、6平、0差；不同小规模分布仍有反例，不能认定普遍支配。原 suffix 构造中位0.028882s；从原表复制、增加F、重建对称弧的额外中位0.026649s；完整5乘子诊断中位0.326651s，最长1.230361s。单个程序实际峰值/CPU占用未测；勿直接混同正式提交耗时。开发 N453 全窗 D1-01 根界49.065912→47.585617，N500全窗 DS-01 69.060781→67.627578。逐题 chain_regret_sym_dev.csv；执行脚本 chain_regret_sym_dev.py / chain_regret_sym_bound.cpp。

此结果支持把对称费用加入下一阶段 primal 松弛引导，但**尚不是实际合法解改善**。没有用这组结果反向挑选本轮已经冻结/盲测的候选。

## 7. 可进一步优化的数学分配

每对链可选一个共享权重 λ_ab∈[0,1]，取 δ_mix=λ_ab δ_suffix+(1−λ_ab)δ_forward。两方向各自沿该对链 telescope为相同 actual pair excess，所以总 regret 仍 C−LB。不能把逐弧的两套费用独立取 max 后相加（会破坏一致账单分配），而可以优化所有 λ_ab 后形成一套完整有效的价格模型，或取各模型完整根上界的 min。与 rank 模型可再联立每任务出、入、slot 的非负总和1份额，固定其他耦合价时每个局部最小费用关于份额/混合系数是凹函数，负收费最大指派凸，可正规凸优化。注意如果同时优化 λ_ab 和端点份额，乘积为双线性，需改为按 pair/端点直接分配联合份额或分块优化，不要宣传为整体凸。该推广未实现。
