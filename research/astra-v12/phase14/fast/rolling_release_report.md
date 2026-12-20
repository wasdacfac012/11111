# V14 后续快速受限TSP检索：Balas–Simonetti异质位序窗释放

## 有价值的联网文献（实际联网检索，未取用外部实现）

1. Egon Balas, Neil Simonetti, *Linear Time Dynamic-Programming Algorithms for New Classes of Restricted TSPs: A Computational Study*, INFORMS J. Comput. 13(1), 2001, DOI https://doi.org/10.1287/ijoc.13.1.56.9748；https://www.researchgate.net/publication/2414509_Linear_Time_Dynamic-Programming_Algorithms_for_New_Classes_of_Restricted_TSPs_A_Computational_Study 。以初始序为基准，若原rank差≥k则要求保留相对顺序，较近者自由穿插；更一般允许城市各有k(j)。以层状网络完整求出该限制邻域中的最优TSP路径，时间固定k时线性于n、指数于k，邻域本身可指数大。论文还有时间窗、目标时间及收缩已有好弧再迭代应用。**迁移价值**：让每任务释放量不同，复杂度由同时未决任务而非最大单个任务位移决定。原TSP加性边权不能直接覆盖Astra费用/非线性硬预算；本实现重新计算每次真实费用、只做精确舍入标量求解。这是城市特定displacement思想的受限DP迁移，不声称作者论文已处理本题整数资源或非线性。
2. Özlem Ergun, James B. Orlin, *A dynamic programming methodology in very large scale neighborhood search applied to the traveling salesman problem*, Discrete Optimization 3(1), 78–85 (2006), DOI https://doi.org/10.1016/j.disopt.2005.10.002；工作论文 https://hdl.handle.net/1721.1/7387 。从标准TSP集合DP选择多项式数量的状态而非任意枚举路径，可间接定义指数路径邻域；统一解释Balas–Simonetti和dynasearch。**迁移价值**：把“一个固定搜索半径或一条固定骨架”替换成逐层活跃任务定义的状态图。难点不是图存在，而是自适应选择哪些区间释放有真正的成熟见证增益，且资源标签最坏指数，不能把标量多项式误称原问题精确。
3. Toni Pacheco, Rafael Martinelli, Anand Subramanian, Túlio A. M. Toffolo, Thibaut Vidal, *Exponential-Size Neighborhoods for the Pickup-and-Delivery Traveling Salesman Problem*, Transportation Science, 2023, DOI https://doi.org/10.1287/trsc.2022.1176；预印本 https://arxiv.org/abs/2107.05189 。将4-opt与Balas–Simonetti邻域适配取送先后约束，并给出多个嵌套2-opt的指数邻域O(n²) DP；经典成对重定位由O(n³)改O(n²)。**迁移价值**：先后约束应进入状态转移，而非DP后破坏候选；长距离复合位移可保留内部好弧。该paper是特殊一对一pickup-delivery，并非一般SOP任意先驱DAG或原非线性目标；不能直接移植其2k-opt复杂度。本原型使用完整前驱闭包，允许任意原题DAG。
4. Yaroslav Salii, *Revisiting dynamic programming for precedence-constrained traveling salesman problem and its time-dependent generalization*, EJOR 272(1), 32–42 (2019), DOI https://doi.org/10.1016/j.ejor.2018.06.003 。SOP位置相关DP和受限状态研究，结构化先驱集合使中小实例精确求解有价值。**迁移价值**：Astra可利用真实窗口与人工释放窗口的交来限制状态，如本原型；一般大width输入仍受指数爆炸。
5. Daniil Khachai, Ruslan Sadykov, Olga Battaia, Michael Khachay, *Precedence constrained generalized traveling salesman problem: Polyhedral study, formulations, and branch-and-cut algorithm*, EJOR 309(2), 488–505 (2023), DOI https://doi.org/10.1016/j.ejor.2023.01.039；https://www.sciencedirect.com/science/article/abs/pii/S0377221723000735 。近期相关SOP/PCGTSP精确研究（一般化集合访问模型）的新有效不等式及branch-and-cut。不是位移释放论文，不能作“最快adaptive displacement已发表”依据。对本题，系统性先后割可辅助全局界但4.3秒内重新MILP不一定实用。搜索中未找到2024–2026直接证明任意DAG、硬budget、非线性SOP在Adaptive displacement全局有新突破的可信论文，不虚构。

这些来源支持“加性受限TSP的精确指数邻域快速DP”而不是“通用原题的多项式全局精确解”。Balas–Simonetti包含城市各自k(j)；本原型异质位置窗不一定等同其一侧相对顺序约束，需独立证明；也不声称文献创新为本轮原创。未打开任何外部代码仓库/抄用参赛代码。

## 与Astra旧方向差异

V12 AstraHoleExact 等固定非连续holes的其他位置完全固定，孤立点必须同时找到两个好固定邻居；AstraBlockDP_v1/v2/v3做块重排、在固定backbone中插入有限集合，并有原窗口活跃宽度压缩。后者已证明稀疏原窗插入仍多数成熟见证不增分，不能重复称新算法。V47已有两/三链交织，AstraRoll是双指派后继policy rollout。V14 rolling chain按真实先驱链的进度格，宽>4通常不可用。

此处所有任务都可能获自己的人工释放窗 [l_i,r_i]，并非先划出一批selected任务，其余保留相对顺序的backbone；每任务当前rank必在人工窗内。 DP枚举任意满足这些异质窗的排列，允许相邻任务、远程任务及其跨越的中间任务同时重排。限制每个绝对位置可参加的活动窗数K，**不限制最大单任务位移，不使用固定半径**。即使某任务跨越上百位置，其他位置只增加少量并发未决项。工程上的关键新增点是由整个当前路线的实际relocate/swap需求竞争释放区间，形成不同尺度的自适应窗，而非原有链/固定洞/固定backbone。仍是一个数据依赖的受限邻域，不覆盖完整原问题。

## 模型、证明与流程

给定现场合法见证p，rank(i)；初始人工窗 l_i=r_i=rank(i)，始终保持原 Lo_i≤l_i≤rank(i)≤r_i≤Hi_i。对全路线候选一次单点relocate和非近邻swap，评估其真实增量gain、risk和累计费的固定anchor切线代理（可超预算，不作安全剪枝）。relocate跨越的所有中间任务产生一格位移需求，swap仅两项互换位置需求。原前驱、窗口对单项relocate检查；swap的预筛可较松，最终DP无条件检查真实约束。每个原位置保留最高12个代理候选，再全局排序。逐候选将所有需求并入相应任务连续窗口，若任意绝对位置v的覆盖数 |{i:l_i≤v≤r_i}| 超过K则不释放。该greedy释放只定义邻域，绝非证明最有价值的窗；不接受任何预存题目答案或输入指纹。

令第t层已经执行前t项，定义：
- D_t={j:r_j<t}：人工截止早于t，必须已执行。
- A_t={j:l_j<t≤r_j}：既可能已执行、亦可能未执行；用bitmask m记录已执行项。
- C_t={j:l_j≤t≤r_j}：位置t的所有可选项，|C_t|≤K。
- 状态 (t,m,last)。真实已访问集合 U=D_t ∪ M(m)。last 只能属于 C_{t−1}（根是虚起点）。强制 |m|+|D_t|=t。n=末层，A为空且D全体。
- 每层固定输出 O_D 与mask输出 O_m 可预计算；下一任务j新增精确整数账单 (O_D+O_m)p_j，收益风险为 last→j。
- 从C_t选一个j，要求j∉U、preds_j⊆U；且所有r_i=t的任务在此次执行后均在已访问集合。令下一mask为 (U∪{j})∩A_{t+1}。该集合映射可对mask预计算并附加j位。

**完整几何等价定理：** 所有满足人工窗、先驱、唯一访问的全排列的前缀依定义对应唯一(t,m,last)，且该转移均合法。反向任何从根达到末层的转移路径每次只加一个未访问、先驱已执行、当前人工窗合法任务，失效deadline前均已执行，并终态所有任务完成，故满足原几何约束。r_i<t是严格小于，因为已经填过0..t−1；闭区间界不能误用≤t。真实累计账单按后执行任务加此前全部输出×费精确收费，无任何重复或缺失。

固定H>0（当前质量），μ/M≥0，T=10^9，M=10^6，边权
    W = ceil(T*g/H) − (T/500000)r − floor(T*μ*c/(M*B)).
每状态保留最大整数标量前缀值，完整滚动DP求该明确舍入标量的受限最大值。该值未严格条件化硬预算，可产生超预算路线；回溯全排列用原eval真实验收，仅保留合法且真实非线性分数提高的候选。若第一次提高，则可用新见证重建一次全部人工窗。即使遍历切线，原非线性最优不一定是支持路径；**不声称受限非线性全局，更非原全局**。未完整完成或时间cap则原合法warm直接保留。严格非线性精确版本需在同状态保留(C,X,R)资源标签并用预算、仿射/条件后缀界，最坏标签指数；此阶段不实现。

复杂度：给定人工窗和K，最多 nK2^K 个含last状态、O(nK²2^K)标量转移；滚动值 O(K2^K)、父(m,previous last)历史 O(nK2^K)，本原型4byte/trace，独立80MiB保护。原闭包/弧矩阵O(n²)。释放阶段候选relocate/swap O(n²)；当前单点前驱检查直接遍历关系，最坏O(n³)，可由各任务最早successor rank/最迟predecessor rank压为O(1)；每位置最多12个候选参与释放，各扫n个位置，O(n²)，排序O(n log n)。完整组合邻域指数大，但仅当K固定才线性于n的DP核，整个实现不声称每n线性。所有官方外部时间须计入现场warm生成。

## 实现与实测

编译与运行：

    g++ -O3 -std=c++17 -march=native phase14/fast/rolling_release.cpp -o phase14/bin/rolling_release
    ./phase14/bin/rolling_release 1.1 <live_witness_file> 9 < instance.in

显式audit参数路径会输出构造的人工窗和H,μ,T，仅用于独立数学检查；不会用该文件作输入。C++源码独立，无旧冻结修改。

小规模：72个独立n4–9随机窄链/DAG实例，每例选随机合法warm并固定3个价0,1,4，216次完整人工窗受限标量DP与Python独立全排列精确整数真最大值相同。5655条限制图几何合法、4299条预算合法，133组相对随机warm真实提高；它验证模型，不是成熟基准收益。日志 `rolling_release_small.log`，逐题 `rolling_release_small/results.csv`；这些不是正式盲。

成熟开发诊断：历史V13 V47对照35普通+压力实例的mixed第一轮完整4.12s热启动（已揭晓/历史合法路径，仅作显式开发warm）。新核1.1s内部、1.35s外部、256MiB、CPU0单线程，固定K=9、μ=1。35/35合法且无外限失败，35题全部完成标量DP。实际增分仅1题 **DS-02 31.6740943622→31.6766189032（+0.002524547）**，其余34平；最大单任务release距离294（DS-01），全部width≤9，最大实测wall 0.03352s、RSS82816KiB。证明大位移低活动width确可运行，但**成熟见证增量近乎零**，不能晋级或称通用突破。逐题CSV `rolling_release_dev/results.csv`、日志及stdout/stderr全部保存；这是历史warm额外时间诊断，未做同4.3秒完整组合，更非新盲。

失败原因：局部relocate/swap切线代理即使同时释放很多窗口，仍倾向那些可单独接上既有好弧的改动。成熟路线的主要瓶颈可能是保留高质量内部弧的数个整段一起重连，未必可由单点候选需求找到。释放宽度扩大或再跑大量随机窗，很可能重复V12孤立洞/块插入的负结果。值得探索的不是K/温度微调，而是用增量可证的跨段连通性/双指派交替环/邻接弧冲突决定自适应区间，乃至允许区间域不连续（按真实候选相邻弧构造更集中状态集），并结合完整预算条件价以免标量最佳超预算遮住次佳合法路径；这些还未实证，不估计官方分数。

本轮回答“最快受限货郎担方法”的严格结论：当结构能保证小的并发位序未决宽度K时，Balas–Simonetti类完整动态规划是重要的O(n·f(K))精确加性邻域方法，真实Astra人工位序窗核在历史开发上确实极快；但现有实验否证简单自适应位移释放足以大幅改进成熟一般解。宽度小的全原题可由既有V13/V14完整图数学求解；高宽一般情况仍需新的有信息结构选择而非直接套固定参数。

附加失败定位：对34个仅跑一张释放图的成熟零增分实例，用独立Python按同H、μ、逐边整数舍入重算原warm标量值，与C++完整受限标量全图真最大值比较。30/34 **完全相等**（标量层面亦无改进），仅D1-05 +0.002066474、D1-12 +0.002083363、D2-20 +0.008242540、DS-05 +0.007085736（归一线性值），但都未带来合法真实得分增量。四题究竟是超预算或非线性退化，当前日志未记录未接受支持路径，不能未经确认归因。但30/34精确标量平台是直接证据：仅扩大搜索时间或优化转移速度不会改善同一人工窗邻域；首要瓶颈在释放结构/原目标处理。见 `rolling_release_diagnose.py/log`、`rolling_release_dev/scalar_gap.csv`。
