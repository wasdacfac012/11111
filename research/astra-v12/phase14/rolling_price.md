# V14 设计备忘：将 price_main.inc 多价残差 DFS 移植到隐式几何滚动图

**仅数学和工程容量设计，没有新增实验结果、未修改现有候选。** 参照 `price_main.inc` 的精确整数阈值与多价后缀 bank，以及 `AstraRolling.cpp` 的完整窗口理想集几何。目标是保留每个前缀的严格条件价格上界、同时摆脱显式 RNode/邻接图和全层 int128 值表。不是将原问题变成多项式精确求解。

## 1. 直接迁移公式：从显式图价表到隐式(q,last)

原价权（H 为质量 anchor，B 是预算）：

    W_H(i,j,c) = (500000 g_ij − H r_ij) B − 500000 H c
    A_H = 500000 H B
    W_H / A_H = g_ij/H − r_ij/500000 − c/B.

原 `price_main.inc` 对给定H完整图保存精确后缀 U_H(q,last) = max 剩余 W_H 总和。前缀真实增量 G,R,c（c 不含固定账单；固定账单在原 threshold 内按原公式处理），精确前缀权 W_H(pre) 由整数原始资源一次算出。若

    W_H(pre) + U_H(q,last) ≤ threshold_H(incumbent)

则原有严格有理对数阈值证成立。多H各自成立，任一剪枝成立即安全。下面所有量化只允许将 U_H 换为**保证不低于原值的 Ū_H**，不改变原 threshold 和真实 prefix 权。

链进度几何仍用 rolling_theory.md 的 L_a(t),U_a(t) 窗上下端和 N_ab(q_a) 理想集条件。对进度 q→q+e_b，两端都满足几何条件当且仅当这条几何转移满足当前任务窗口和前驱；但单个几何cell可不可达或无补全，不能自动当作可行。窗口是闭区间，t项已执行只表示执行位置< t，故几何上下端必须用 Hi<t 与 Lo<t，而非≤t。

设 U 为全部枚举几何cell，J 为行数，W≤kU+1 为包括末链的状态数（固定k个槽的实现占kU，不含单独根哨兵），D=∏前k−1链(l_a+1)是省去最长链的密集平面格数。每层用(k−2)个固定计数的最后二链连续行存 (first,count,off)；给定层t和混合进制 idx，用该层行二分查找确定是否存在、以及 compact cell id=layer_off+row.off+idx−row.first。DFS只保存真实q、last、输出O(q)、真实prefix G/R/c、路径栈。产生子 idx+stride[b]（省略链则同idx），查下一层行；窗口/理想集条件也可直接O(k²)核对作为调试。费用 c=O(q)fee_j，无需存每条边。

逆向从终层至根对每个几何q做

    U_H(q,a)=max_b [W_H(i,j,O(q)fee_j)+U_H(q+e_b,b)].

没有任何几何合法且可补全的子则值为−∞。终态可存在的末链值0；根用特殊末项n。每层 idx **升序**，因为子 idx≥父 idx，严格更大者尚未覆写，同idx者在覆写前完整读。stamp必须匹配子层，不能引用过时槽；与V14正向降序原位滚动完全对称。若已完整滚完所有后缀且证明U=−∞，该状态才可判定不可补全；未建完或缺失缓存只能当未知。

未压缩时 bank 约16·W·d bytes（d个H）。显式图不再需要，但任意DFS访问层的价格值必须仍可查询，仅有最后滚动平面无法支持DFS条件上界。

## 2. 首选方案：**精确滚动，存储时单次向上量化**

这是本迁移最值得做的压缩。对每个H保留两种表示：

- 计算阶段 exact int128 rolling U_H（仅1个密集平面或2个实际稀疏层），使用原整数 W_H，不舍入递推。
- 完整后缀值离开当前层前，将该值单次向上量化并写入持久价格bank；未来DFS读取压缩表，而下一次DP递推仍读取精确工作平面，**不使用量化bank**。

固定正整数粒度Δ，存 signed32/24 等 z=ceil(U/Δ)，恢复 Ū=Δ z≥U，单次存储误差满足 0≤Ū−U<Δ，**不随剩余路径长度累积**。负数必须使用真正数学 ceil，不能把C++负数除法含糊作 floor。可定义 ceilRatio(z,d)=−floorRatio(−z,d)，使用父版现有精确floor。DFS不改 prefix 整数权及 threshold，比 W(pre)+Ū≤cutoff。相等时仍安全。

量化正、负溢出分别处理：

1. 上端正溢出绝不能直接截到可表示最大值（向下舍入会错误剪枝）；标记为 +∞/unknown，跳过该价对该状态的剪枝。
2. 极负下端可以向上截断到最小有限码（这是更松上界）。若使用特殊“证无后缀”的−∞码，必须来自完整逆向不可补全证明，不能用作普通溢出。
3. 任何时间cap未完成的层或价，按 +∞/unknown 或整表丢弃；绝不把缺失值当−∞。

推荐根据层精确值范围自适应偏移量化，尤其 int16：

    base[t,H] = min 有限 U_H(q,a) 于该层
    Δ[t,H] = max(1, ceil((max U_H − base[t,H])/65533))
    code(q,a) = ceil((U_H(q,a)−base[t,H])/Δ[t,H])
    Ū_H = base[t,H] + Δ[t,H] code.

65534和65535可分别保留给证无后缀和未知；普通code 0..65533。base、Δ本身 int128，每价每层两个16byte字段，N500仅~15.3KiB/价。计算层后先扫描有限min/max，再连续写量化表；若 outlier 导致粒度过粗，可用中间范围加溢出unknown，仍严格但剪枝弱。32bit或24bit也可使用同一方法。每层的真实误差严格≤Δ−1；若同层分布很窄，它远好于对全局绝对值强行压到16bit。**只编码最终值，不将该层量化值递推到上一层**，是无累积误差的核心。

对价格的尺度、剪枝松弛量作可解释估计：令 q_scale=S，Δ=ceil(A_H/S)。真实 normalized log 误差

    ε = (Ū−U)/A_H < Δ/A_H ≤ 1/S + 1/A_H.

若 int32 使用固定 S=10^8，理论可表示 normalized范围约±21.47（预留sentinel后略小），在H接近正常质量anchor时很宽裕；若少数不常见H/状态超端，使用上述溢出规则。若 Δ=1，原W已是整数则上取整完全无损。纯数学上，相对同一精确标量切线，上界分数至多乘 exp(ε)（若已达100平凡界则再取min）。例如对25分水平：
|粒度选择|单次log损失上限近似值|25分水平最大附加界差近似值|
|---|---:|---:|
|S=10^8|1e-8|2.5e-7|
|S=10^6|1e-6|2.5e-5|
|S=10^5|1e-5|0.00025|
|16位层内跨度2、65533码|3.05e-5|0.000763|
|16位层内跨度10、65533码|1.53e-4|0.00382|
|8位层内跨度2、253码|0.00791|0.1984|

以上是 **给定跨度下的算术误差上限，不是实测跨度或预计提分**；实际层跨度必须由计算中测得的精确min/max决定。严格证书不允许用误差容忍替代真正上界；误差界微小也可能阻止区分相邻近优解，导致未能证明而非错误证明。若持久价格bank主任务是强剪枝，我推荐1个32bit最强价+若干16/24bit辅助价，而非所有价都粗到8bit。量化后若根无法证明全局，仍可使用不量化的滚动根值独立报告严谨根界；不能声称量化DFS已经全球完成。

## 3. 备选方案：递推也量化，明确误差累积及残差方向

若宽4的密集 int128 工作平面内存过大，使用单一Δ对每条边 ceil(W_H/Δ)，在64位或经过严格范围检查的32位平面上执行精确整数 max-sum，再写同单位价格表。每一条边的Δ单位舍入是向上，于是路径上界有效；但从深度t至末尾有 n−t 边，严格误差上限现在变为 (n−t)Δ，而非Δ。N500时S=10^8给根log附加误差至多约5e-6（25分约0.000125），S=10^6给约5e-4（25分约0.0125）。这一版可降低工作平面和算术开销，不能与第2节的单次存储误差混为一谈。

原价权在最坏参数下必须保留有符号大整数：H≤Q+100000(n−1)<10^8，B≤10^15；整条合法几何路径G≤49.9e6、R≤499000、变量费 C≤50000·10000·n(n−1)/2≤6.2375e13。其中正收益项 ≤2.495e28，负风险及费项之和绝对值 <5.31e28，整条整数W落在约±5.4e28（远超64位，约在2^96内）。不能直接把 parent 的 ZZ 转为int64。固定粒度缩放需考虑**不满足预算**的几何路径，因为未通过硬预算的后缀也参与松弛；过小H或B时 normalized范围可能很大。任何算术saturation仅可向上；+∞必须传播而不能参与普通减法。

若采用残差访问，精确 potential 满足 r_edge=U_H(parent)−W_H(edge)−U_H(child)≥0。累积真实残差恰为 U_H(root)−[W_H(prefix)+U_H(q)]。若直接存残差下取整 floor(r/Δ)，它给安全损失下界，但每步量化误差累积，且每(q,last)的至多k条残差导致 O(kW)持久表，更费空间。不应以两个独立向上量化potential直接相减当作非负严格残差，这个方向差值不确定。若由单次量化得到每state的区间 L= Ū−(Δ−1) ≤U≤Ū，可以取

    r_lower = max(0, L_parent − W_H(edge) − Ū_child),

但累加仍有误差。**工程首选**：维护真实prefix W_H或由其G/R/c按O(1)整数计算，直接与每状态 Ū 查询比较，保持单次误差；量化值可自由用于子排序（排序不承担证明）。不存全边残差。

## 4. 硬预算最小费用 oracle 的低内存存法与预算投影

反向同样在几何层滚动精确整数 d(q)=min_b O(q)fee_j+d(q+e_b)，不需要末链。工作平面用64位，保留persistent每q的d。DFS实际前缀c> B−C0−d(q)时严格不可能。压缩d必须**向下**：

    δ_C = max(1, ceil(max(0,B−C0)/(2^32−2)))；
    code_d(q)=floor(d(q)/δ_C)，d_lo=δ_C code_d≤d.

若精确 d> B−C0，可以用专门structural/budget-infeasible sentinel（因为任何真实prefix c≥0）；不可达也须经完整DP证实。32位可预留2个码，误差相对B约≤2.33e-10（加整数粒度项）；原B≤1e15时δ_C≤232831。24位对应约5.96e-8B，16位约1.53e-5B；对极紧预算接近Smith路径的例，最后一种误差可能吃掉显著比例预算松弛，不推荐用16bit代替精确最小后缀费。其误差只弱化删边，不让最终非法解过关。DFS必须依旧用真实硬预算检查完整路径。

原SparseResource先有精确前缀最小费用m(q)和后缀d(q)，严格预算边投影条件

    C0+m(q)+c_edge+d(q')≤B.

隐式版可额外滚动并保存m和d；若二者32bit floor压缩，以 floor下界和超过B才删边，安全但不再严格充要边投影，可能保留多余边。若完整几何不大且预算极紧，优先存64bit精确m,d，由此在后缀价格递推时即时拒绝不可能弧，能减少price松弛对超预算几何路径的偏爱。若空间不足，仅存d、在DFS以真实前缀c检查，仍安全但根界可能弱。不能用限制在采样路径并图上的d替代完整几何d作全局证明。

## 5. N500 的具体容量（全为MiB，2^20 bytes）

以下U及D对三个已知开发例取上一轮滚动日志；“4-full”将同链长四链 C13-12 全部放开窗/交叉约束、理想化 U=P，纯理论容量场景，不是新实验。固定每q的k个last槽是保守计数 W=kU，实际部分槽因q_a=0等无效可省但满宽时节省极小。容量按实际k槽，C++应使用平铺数组或按k特化；若沿用固定array<ZZ,4>，三链工作平面会多1个槽，须另计。Row按12byte (sizeof实际需再确认)，仅计有效数据、不计vector超额capacity。表中每价只是持久价数组，不含滚动工作区、费表或其他bank。

|例|k|U几何cell|D单平面|W=kU|
|---|---:|---:|---:|---:|
|C13-07|3|717,206|28,056|2,151,618|
|C13-12|4|374,502|2,000,376|1,498,008|
|R05三链全窗|3|4,713,408|28,056|14,140,224|
|理想4-full|4|252,047,376|2,000,376|1,008,189,504|

|例|每价128bit|每价64bit|每价32bit|每价24bit|每价16bit|每价8bit|
|---|---:|---:|---:|---:|---:|---:|
|C13-07|32.83|16.42|8.21|6.16|4.10|2.05|
|C13-12|22.86|11.43|5.71|4.29|2.86|1.43|
|R05全窗|215.76|107.88|53.94|40.46|26.97|13.49|
|4-full|15,383.75|7,691.88|3,845.94|2,884.45|1,922.97|961.48|

|例|单64bit费用表d|单32bit费用表d_lo|密集精确128bit滚动 (16k+2)D|行元数据约|
|---|---:|---:|---:|---:|
|C13-07|5.47|2.74|1.34|0.28|
|C13-12|2.86|1.43|125.91|0.72|
|R05全窗|35.96|17.98|1.34|0.64|
|4-full|1,922.97|961.48|125.91|约45.60|

**宽4稀疏层不能浪费125.91MiB的密集精确工作区。** 已有行几何可直接按层把所有有效cell的k个ZZ紧密放进 vector；保留前后两层，令 M_t 为第t层cell数，工作值≤16k(M_t+M_{t+1}) bytes。子idx定位可用两种方式：每层 compact row二分查找（较慢、无密集map），或全D索引数组存uint32当前子层compact offset+uint16 stamp约6D bytes。逆向每完成一个层才把索引map替换为当前层对应关系，下一次仍只有匹配stamp的索引有效。对C13-12，D约2m时map约11.45MiB，两个相邻层真实cell总数最多U=374502，64byte/cell因此工作有效数据上界22.86MiB；合计约34.31MiB（实际两vector若各自预留至max M、保守容量上界将增倍，应由已知层宽精确分配/统一缓冲区）。远低于密集125.91MiB。对于接近满宽且层接近D的大实例，则反过来选同idx原位密集滚动以节约值表。行索引最好先算J再紧凑一次分配，防止vector隐含扩容接近双倍；J及每层cell数几何生成时已知。

## 6. 建议的硬内存规划：不要仅看 bank.size()

256MiB下建议自限约192MiB“大数组有效数据”并保留约64MiB外部余量给输入弧矩阵、传递闭包、容器capacity、allocator、栈和运行环境。真实RSS需实验测量；192只是工程保守预算而非数学RSS保证。统一预算器在每个新H之前计算：

    M_payload =
      B_rows
      + B_work (精确rolling + index/stamp)
      + B_floor (一个或两个费用oracle)
      + sum retained planes bytes
      + B_trace/reconstruction optional + B_extra_metadata.

数量表可按U、W、每层最大cell数预先准确估计。每价生成时若拟替换旧表，应先释放最差表再分配新表或直接复用其同型数组；不能“先分配第d+1个再pop”在峰值时穿过内存cap。原 `price_main.inc` 的76MiB bank 限制只是一部分，搬到宽4时工作平面必须一起计费。trace可保留rolling原1byte/q或仅根候选检查点；不保留DFS历史全部标签，每个DFS线程仅 O(n) 栈。

具体配置建议（不是性能实测）： 
- C13-07：现价128bit每32.83MiB，76MiB价区只能保留2个整价；两价约65.66，精确m,d约10.94MiB，work/row约1.62MiB。改成32bit 8.21MiB/价，在同budget可保留最多9；混合1个32bit+8个16bit约41MiB足够，最终由时间而非容量决定是否生成这么多。
- C13-12：128bit每22.86MiB，3价约68.58MiB；若还用密集128bit工作区则单这两项已194.49MiB，余量危险。优先稀疏层工作区、32bit最强价5.71MiB+16bit辅助价2.86MiB/个。10价混合（1个32，9个16）约31.45MiB，空间可行但CPU未必允许。紧预算有条件可各存精确m,d，总5.72MiB。
- R05三链全窗：一价128bit 215.76，加精确d35.96、work1.34、row0.64已253.70MiB，还没算输入/闭包、容器、trace，故原128bit直接迁移在外部256MiB下不可取；两价无条件超内存。32bit两价107.88 + 32bit m,d35.96 + work1.34 + row0.64≈145.82MiB，有安全余量；第三价后约199.76MiB且不含其他数组，超过推荐payload。可选1个32bit+2个16bit（总代价同两32位约107.88），或者32bit最强价+3个16bit134.85与两个32bit费用表等约172.79MiB。禁止为生成很多H不加判断地扩容。即便纯内存可留若干压缩价，完整几何每价扫描开销仍显著。
- 4-full：单1byte/last价也约961.48MiB，单16bit按q的费用表480.74MiB。即使极端只存每q一个byte价格，252047376 byte≈240.37MiB，也几乎用光256且丢失last相关性和合理精度；**不能**以这类容量跑完整多价DFS。即使将所有表都舍弃、仅滚动生成根价，k²U≈4.03×10^9 转移候选/价，4.3秒单线程工程期限不应期望完成（复杂度估算，不是具体硬件的数学不可能证明）。宽4而真实行稀疏的C13-12是不同情形，不能把两者混为一谈。

三种旧例每价转移候选数保守上限k²U：C13-07约6.45m、C13-12约5.99m、R05约42.42m。全部12价分别约77m、72m、509m，另外还有重复恢复、量化、费用oracle、DFS。价格表更小不意味着算术成本消失；尤其R05已有3轮普通int64滚动实测约1秒（上一轮，非本设计int128计时），不能据此承诺原ZZ十余价和DFS满足时限。应该在每层检查时钟，对U、最大层、价bank大小先设保守budget，留足DFS。单价完整根界+合法见证常已足够有价值；可用主agent最后分歧证书直接比较非见证路线，无需bank大范围存储。

## 7. 分块/检查点不天然解决 DFS 随机访问

滚动构造标量路线可以像V14已有办法存少量检查点，逆向恢复每块仅重算一次；但残差DFS在任意深度频繁回到不同q，只有块边界层价不够做内部条件剪枝。如果每次DFS进入一块都重算整个后缀块，最坏可反复指数触发；不能宣称仍只两遍。可行的保守方式：

1. 优先完整压缩最强1–数价，以直接随机访问支持DFS。
2. 资源极紧而图庞大时只存部分深度的压缩价/费用，内部未存state的上界按+∞或另一个**已证明更松**的独立收益/费用界。DFS经过存价层时才用该价；严格但剪枝较少。可用缓存块数组，有失效/逐出时必须回到+∞。
3. 若想对只存checkpoint的完整价进行高效率内部值恢复，改变搜索组织：分层/前缀分组，按块处理所有仍活跃标签，重放块价一次；这实际上回到资源标签frontier结构，必须控制其指数膨胀、证明未展开覆盖。不是简单移植DFS。
4. 宽4满窗或一般宽度>4，直接退成熟warm/受限支持图，不报告完整图已证。未知节点的价格和资源表不能当作无解。

## 8. 推荐最小实现流程

    geometry = enumerate closed-window ideal rows; compute U,J,D,M_t
    if geometry interrupted or payload estimate infeasible: return actual warm; no exact flag
    compute exact rolling d, optionally m; store exact or downward d_lo, m_lo
    choose work representation (dense inplace vs sparse two layers)
    for H chosen by original price anchor scheme:
        if no time reserve or no space: stop creating planes
        allocate/reuse compact compressed plane only after capacity check
        compute exact int128 reverse rolling U_H
        write each layer's upward rounded state values and exact min/max bases
        if interrupted: discard incomplete plane entirely
        complete root value/optional rolling trace may improve actual legal witness
        decide keep/discard by original root excess/H, refresh exact thresholds
    DFS(q=0,last=sentinel, G=R=c=0):
        lookup full-geometry slot; missing unknown cannot cut
        if structurally proven no suffix or true C0+c+d_lo>B: safe reject
        for each complete bank plane:
            if state stored finite and exact prefix_W + upward(U_H) <= cutoff_H: safe reject
        if full: verify true hard budget and evaluate candidate
        otherwise enumerate every eligible child, using coarse price only for order
    exact proof only if all paths processed or strictly excluded, numerical incumbent check passes
    on interruption preserve actual witness, valid independently computed root upper and incomplete status.

该迁移把价格表存储从每状态16byte降到每价2–4byte并保留严格上界，且去掉显式RNode/child表；并未消除DFS最坏指数、价扫描 O(d k² U)、链宽增长的组合爆炸。对满窗大宽4，资源和时间均无希望靠量化本身跨越，正确选择是拒绝完整证明而继续其他受限/启发式搜索。
