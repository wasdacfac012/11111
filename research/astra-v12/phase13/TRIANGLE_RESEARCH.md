# V13 六状态重叠三角因子：整数实现、严格验收、开发诊断

本轮依照 V12 overlap_rank_dual_design.md，将其中**可验证的六状态 cut 和 min-marginal 坐标核**实现并独立验证。采用 C++17 单线程，所有实验固定 CPU3（taskset -c 3），无改动 V11/V12 源码。仅优化纯顺序账单下界，并未把收益弧、slot AP、真实分数全部绑定；不能把以下上界实验解读为实际得分提升、官方918预估或正式盲测。所用历史小题、开发题均不是本轮秘密盲测。

## 1. 文件与复现

- AstraTriangle.cpp：复用旧 AstraJoint.cpp 的输入解析（原 main 改名包含），独立实现链覆盖、pair bill DP、全方向 min-marginals、6态 cut、严格整数双边价格、懒分离和精确坐标更新。支持通用 additive pair costs，仅正式输入使用 w_ij=tok_i*fee_j。
- AstraTriangleTrace.cpp：历史开发 witness 的严格条件下界诊断；witness 完全不参与价格训练，仅用于验核。
- AstraTriangleTrace_check.cpp：随机小规模前缀穷举。
- triangle_bench.py、triangle_trace_bench.py：实验脚本，所有失败保留在 CSV。
- 三个程序单独编译，例如：
  g++ -O3 -march=native -std=c++17 phase13/AstraTriangle.cpp -o phase13/bin/AstraTriangle
  g++ -O3 -march=native -std=c++17 phase13/AstraTriangleTrace.cpp -o phase13/bin/AstraTriangleTrace
  g++ -O3 -march=native -std=c++17 phase13/AstraTriangleTrace_check.cpp -o phase13/bin/AstraTriangleTrace_check

完整命令：
  taskset -c 3 phase13/bin/AstraTriangle --selftest 1600 130228
  taskset -c 3 phase13/bin/AstraTriangleTrace_check --selftest 1000
  python phase13/triangle_bench.py --inputs 'phase12/small_exact/inputs/*.in' --out phase13/triangle_small112.csv --cuts 100 --sweeps 3 --seconds .5 --audit
  python phase13/triangle_bench.py --inputs 'phase12/dev/inputs/*.in' --out phase13/triangle_dev.csv --cuts 100 --sweeps 2 --seconds .45
  python phase13/triangle_trace_bench.py

AstraTriangle 默认从 stdin 读原始题面，输出 CSV 诊断，不是比赛输出器；用 maxcuts, sweeps, seconds 作为可选三个命令行参数。其中 seconds 是建立完根 pair 后 run 的内部截止，不含读取/解析、链覆盖、初始 pair DP；也是固定工作预算+时钟截断的一轮开发诊断，不属于正式等时限算法对照。所有具体数字见 CSV，未声称有随机路线或分数。

## 2. 定义、严密数学核

真实账单 C(P)=fixedBill+Σ_{i先于j} w_ij，题面 w_ij=o_i*p_j≥0。本轮用 I64 数据和 int128 检查加法、差值，有界 INF 不参与算术；价格改变后局部费用可以为负，但 DP 是 DAG，仍可精确求最短路。

链覆盖由强制前驱或位置窗严格不可重叠关系构成；不同任务相同闭端点也不允许同时占同一位置，故 Hi_i<=Lo_j 足以推出 i 在 j 前。链内收费固定。每 pair a<b 的 DP 选 A[u] 在 (u,v) 的基础跨链费用 = sum_{j≥v} w[A[u]][B[j]]，选 B[v] 则对称。转移必须满足投影必要 rank window t=u+v, t+outside 与真窗相交，并已选所有该另一链的必要前驱。价格 θ_ij 仅在 i 在 j 前时结算一次：A 的选取弧加另一链剩余任务的价格和。真实 pair 能量正好是其费用 + Σ θ_ij z_ij。

对任意 pair DP 前缀 F、后缀 D，选择 i=A[u] 的全路径强制最小 m_i(v)=F(u,v)+edge_i(u,v)+D(u+1,v)，不可达或非法为 INF。强制 z_ij=1 取 v<=index(j) 的前缀最小，z_ij=0 取 v>index(j) 后缀最小。因此一张 DP 同时得全部方向 min-marginal，计算 O((l_a+1)(l_b+1))，总共 O(n²)（不含链覆盖最坏 O(n³)）。

### 三任务切分和 guaranteed gain

三个不同链各取任务 i,j,k，按链顺序编号 A,B,C；3个方向 bits z_AB,z_AC,z_BC。8种 bit 编码去掉 010、101（成环），剩 6 态，额外移去对应 pair DP 本身不能实现的方向。真实排列诱导的 3bit 状态一定合法。

每 cut 与其3个 pair 的共享方向有独立消息 θ_e。Pair 侧总价格累加 +θ_e*z，cut 侧减 θ_e*z。任意真实排列共享同一 z，严格相消。全局 D=C_fixed+Σ_pair min energy+Σ_cut min energy<=C(P)，重叠因子允许多次共享同方向，但每条消息必须有唯一负号镜像。不能把新切与原始账单重复计费。

若3个不同 pair 的独立最优方向构成严格三环，各反向最小额外费 d1,d2,d3>0，则新建 cut 并从各 pair 转移其当前方向 min-marginal。设 a0,a1 有限，更新 θ=a0−a1 给 pair（加在 z=1），cut 给其负号。两个 pair 条件值同为 a0；总根 D 增量严格等于
  min_{s∈cut_domain} Σ_e (a_e[s_e]−min(a_e[0],a_e[1]))。
其中不可行方向由 cut domain 排除；一个方向 INF 时不计算消息，该方向在真实状态被硬禁止。由于任一6态反转至少一条严格成环偏好，故 D 增幅≥min d_i>0，强制方向可看作逆向损失 INF。独立插入的3个 pair factor 不同，且在新切前各自边际当前有效。代码对每次插入精确算 predicted，并核验实测 D_new−D_old 等于 predicted。

### 现有 cut 的 coordinate exact update

对某共享 z，独立当前 min-marginals 为 a0,a1 及 b0,b1。追加价格 δ 到 pair，对 cut −δ，其 pair+cut 最优值和
  min(a0,a1+δ)+min(b0,b1−δ)<=min(a0+b0,a1+b1)。
δ 取 a0−a1 与 b1−b0 间的任意整数即可达上式，程序用中点。严格增益就是 min(a0+b0,a1+b1)−min(a0,a1)−min(b0,b1)，代码对每次实际更新与预测增益检查精确相等，单调不减。若一方方向不可行，则当前原型跳过该 coordinate，而非做 INF 算术；仍然严格安全，但没有利用额外的域传播。允许零增益 plateau update 为后一轮传价作准备，本轮有实测其多数时候只占计算，未来应懒选择正增益或按潜在变动调度。不是证明了全 dual 最优。

三环分离利用 strict Out/In bitset。对已有严格 i→j，Out[j]&In[i] 找候选 k，按三边 bottleneck reverse regret 最大贪心，必要时只扫描有限个 k，若已选则跳过。该图只连不同链严格方向，不枚举并列最优导致的弱冲突，不保证分离所有 violated cycles（尤其长环）。每加一个 cut 重算受涉及的3个 pair 表，更新其 min-marginal、strict 边；无全量 LP 重求，已有价格继承。三角最坏扫描 O(n³)，位集交约 O(n³/word)，每个 cut 增量 DP O(Σ_{e∈3pair}(l_a+1)(l_b+1))；每坐标更新一张 DP + O(6) cut；实际次数取工作量/时钟上限。存全局价格和边际/损失 O(n²)，位集 O(n²/word)，当前 DP scratch 单张 pair，切因子 O(number_of_cuts)。这不是原 NP 难问题的多项式精确解。

## 3. 精确验证

triangle_selftest.csv（seed 130228，1600 cases，独立重复重新编译后 CSV 逐字相同）：
- mode0：400 无窗无前驱 rank-one 费用、2,569,308 几何合法排列、0 cut、0收紧，吻合独立链纯费用理论。
- mode1：400 较宽窗及随机前驱 rank-one，52,476 排列，71 cuts，50题提高，8次严格正坐标更新。
- mode2：400 更窄窗及随机前驱 rank-one，7,619 排列，66 cuts，54题提高，1次严格正坐标更新。
- mode3：400 人工非 rank-one 的通用 additive pair 成本（仅数学压力测试，并非题面生成器），8,657 排列，250 cuts，146题提高，71次正坐标更新。
- 合计几何合法排列 2,638,060；全部逐排列核验 price cancellation、D<=真实费用、所有 pair/cut 状态可行，每次求 pair 都通过独立交织枚举比对最优值及全部方向边际，共 53,014 边际核验；387 cuts，80次正坐标更新，零违反。3城市人工严格三环 fixture 根0→5=精确最优，6个真排列均验证。该 fixture 明确是通用 additive pair stress，不伪装成真实 o_i*p_j 费用实例。

triangle_small112.csv（已有历史112题，不能称新盲测）：全部112返回0，232,129 几何合法排列全部验核（未以预算过滤，与 V12 117177 条预算合法路线的计数口径不同）；2510 direction marginal 验证；6 cuts，5题严格改善，0正坐标增益，0错误。账单界不违反任何几何可行排列，不限预算。

额外条件 prefix 的数学验证见 triangle_trace_selftest.csv：新生1000题（rank-one，较宽/较窄窗随机前驱），其中119题实际生成168 cuts，专门对这119题全部10,466几何合法排列的91,426个前缀（包含根和terminal）求 priced/unpriced 条件界，0违反，全部终止等于真实费用；23,757前缀新界更强，12,882更弱。未对没有 cut 的881题重复全部 prefix 测试。

## 4. 35个开发题的真实根账单结果

triangle_dev.csv：全部35运行成功。maxcuts100，sweeps2，run内部0.45s。19题根界严格收紧，16题不变；1174个新 cut；总账单下界增317,260,524,939，按题平均额外/预算0.0012370869496112656（约0.12371%）。最大单题 DS-10 约1.9342%；它是很小的3链特例，并不代表一般规模。DS-06 n480 k12 增114,146,592,039（预算约0.6057%）。

旧 V12 chaintriple_dev.csv 的 edge-disjoint 完整三链依不同预处理方式只收紧9题；其根 correction 按题平均/预算约0.0672052%。逐题比较历史报告的 root corrections（非正式同机双轮计时，不同求界范围）：V13更强16题、相同19题、更弱0题。切因子因开销小也适用于 k>32，旧实现则跳过。这是纯账单界比较，不是对任何原 score 上界的点数收益证明。

总计 28,724 次现有 cut 价格更新，仅138次正增益，其中绝大多数发生在 D1-03 及 DS-06。来自新 cut 插入的增益317,069,954,661；现有坐标额外190,570,278（仅占合计约0.0601%）。**不应把大量时间给零增益 plateau 轮转**；下一阶段优先创建可证明冲突增益的 factor，或针对真正条件状态刷新价格。运行内时钟（含读取、链覆盖）总3.386s/35，均0.0967s，max0.5094s；开发CPU3、其它核并行有干扰，不能作为完整提交时限验证。基于时间截断的 cut 数可能受机器负载影响。

详细表见 triangle_dev.csv。此前同一开发数据中的已有根 pair bound 对比亦应基于相同原账单定义，不可把整个新 bound 和既有完整费 bound 再叠加。

## 5. 条件 prefix 的天然增量与反例现象

AstraTriangleTrace 实现严格 prefix bound：对每个 priced pair 的当前投影状态，选取真合法弧时累计 edge+D(child)−D(parent)≥0；对 cut 每条方向在其两端较早者前缀选中时即已确定，将域限制到匹配方向的6态子集，并增加新的 min energy−旧 min≥0。任何真合法补全都必须接受这些已确定局部信息；root D+所有已付非负增量是条件费用下界。沿完整真实路径 price 相消，恰等 C(P)。

35历史开发合法 witness（11692个非terminal前缀），所有 priced/unpriced 界均安全、完整 trace 等于真整数账单。Priced 相对 unpriced base pair 的逐前缀变化：5056更强、986更弱、5650相等。按题平均额外/预算0.00031611055；按题平均取 max(priced,unpriced) 的额外/预算0.00032774969（约0.032775%）。**重要：根界单调增强不保证全部条件前缀增强。** DS-06 的某些 priced 条件界明显低于旧 pair，不能直接替换旧界，应用 max。应该在动态前缀上用新有效价格重新训练/继承；需要进一步实验。

计算条件 trace 仅在已知合法 witness 上审计：每个 pair scratch 重新求一次 D，按全局位置归并其两链真实任务，成本 O(n²)+O(nk)+O(切因子数)，没有每个前缀重求所有 pair。这不是完整搜索器，但搜索中可以保留选定 pair 的 backward D 和 priced transition、cut 当前 domain/min，再对候选增量按所涉及链和 cut incidence 计算，空间为保存的所有 pair tables O(n²)，若每个任务参与过多 cut 增加 incidence 开销。前缀约束改变后，各 pair D 作为放松后缀仍安全；在条件重价时则必须同时维护 fixed energy 与 cut domain，避免已付消息重复相减。

## 6. 下一步与已知瓶颈

- 六态簇比完整三维表性价比更高且天然可重叠、定向懒分离。但当前只看严格3环，局部并列、长环、全局 rank 不一致或多弧收益/风险均未解决；纯费用界变好仍未证明能产生更高分。
- 已有产品化成熟路线仍应作 incumbent。若需要实际构造，先由强制方向边际找局部冲突并定向选择少数可自由插入的远距任务，再用真实得分+前驱窗+预算进行 skeleton 邻域优化；不要只沿便宜费用路径贪心。
- 更强的路线是接入 V12 设计中的 exact slot-count consistency factor T_i，配合 slot AP、相邻弧 AP 行增广。此轮没有实现它，不宣称完成全双指派构造。
- 未来优先验证真实目标能量的价格分摊及按当前 prefix 重新评价/修改局部价格。如果改进不能扩大高分邻域或者证明原目标上界，应把该实现作为证书工具保存，不默认占用4.3s。
