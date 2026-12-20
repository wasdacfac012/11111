# SOP 最快方法证据核查与 FAST 实验建议

本轮实际联网检索原论文、官方基准主页及出版物。使用下面可直接查找的 DOI/URL，不采信普通 TSP 城市数宣传或将多线程结果换算为单线程。以下排序以 **SOP 的证据可复核程度、规模与当前约束的接近程度** 为主，不是跨平台绝对速度榜。没有发现一份覆盖 N=500、非线性收益/风险/费用、位置窗和硬预算、4.3s/256MiB 的可直接套用最快算法实验。论文结果不能换算为 Codeforces 分数。

## 1. 基准及可比性

- [TSPLIB95 公共主页](https://comopt.ifi.uni-heidelberg.de/software/TSPLIB95/index.html)：SOP 是给定起终点的有向 Hamilton 路径，遵循前驱关系，目标为加性弧费；主页有实例和历史上下界（包括 Gouveia & Ruthmair、Ciré & van Hoeve 的结果）。一般 TSP 无此前驱条件，不能代替 SOP。
- SOPLIB06：48题，N=200至700，2档随机弧费范围（0–100、0–1000）、4档前驱生成比例（1%、15%、30%、60%）。原报告给出的数据链接为 [SOPLIB06.zip](http://www.idsia.ch/~roberto/SOPLIB06.zip)。本轮只查阅论文明确的实例表及数据链接，没有声称成功下载或执行这个外部基准。这里的生成比例是前驱输入的比例，并非本项目的位置窗宽度，也不是两者同等难度。强前驱造成可选集稀疏，这一性质与狭窗 DAG 有定性联系。
- 2023 混合 B&B 论文按旧串行 B&B 时间划分 easy/medium/hard，分别以10秒、1小时为界；其 SOPLIB 分布13/21/14题，TSPLIB 41题分布12/7/22。注意这是依赖算法和机器的难度标签，并非输入本质标签。
- 本题目标为非线性真实分：S=100(Q+G)/(Q+100000(n−1)) exp(−C/B−R/500000)。任意固定线性代理的最优路线并不必然真实分最优。合法性还要求位置窗、预算 C≤B，费用 C 具有顺序依赖。下表中的最小化弧费、最优性证书及所有速度都来自 SOP，不适用于本题原目标，除非另行证明。

## 2. 第一等级：原文可审阅、明确实例/运行条件

### A. Libralesso, Bouhassoun, Cambazard, Jost (ECAI 2020), Tree Search for the Sequential Ordering Problem

原文 [PDF](https://ecai2020.eu/papers/1126_paper.pdf)，[DOI 10.3233/FAIA200126](https://doi.org/10.3233/FAIA200126)，见 Sec.3.2、4、Table 1。i5-3470 3.2GHz / 8GB，每算法实例限600秒。18种组合的消融。最优组合为逐倍增长的 beam tree search + prefix equivalence + 很廉价的前缀累计费用下界（或出入度下界）。证明25/48题最优，DFS 对照17题；在未关闭的7题中改善6题历史最好解。1%低约束则严重落后，复杂 MST 界虽减少扩展节点却不划算。下面只列500任务典型实例的记录触达和全证时间（秒），与2015 branch-and-cut 的最佳变体时间单列，机器不同不能直接算速度比。

| 弧费上限 / 前驱比例 | ECAI2020 达历史记录或改善 | ECAI2020 全局证书 | 2015 B&C 全证 |
|---|---:|---:|---:|
| 100 / 1% | 未达 | 未证 | 165 |
| 100 / 15% | 206.5 | 未证 | 未证 |
| 100 / 30% | 1.4 | 6.2 | 2073 |
| 100 / 60% | 显示0.0 | 0.1 | 7 |
| 1000 / 1% | 未达 | 未证 | 1101 |
| 1000 / 15% | 120.8 | 未证 | 未证 |
| 1000 / 30% | 1.7 | 3.8 | 368 |
| 1000 / 60% | 显示0.0 | 显示0.0 | 7 |

早于2020的结果用2015原文 Table 7 核对（下一条）；0.0秒是原报告精度下的舍入，不是零耗时。600秒内表现不能普遍视为4.3秒表现，具体部分500题确实能在几秒得到线性最优，但宽/少约束的500题失败最明显。

**适用条件、复杂度、迁移：** 线性 SOP，等价条件是相同已访问集合和最后节点，前缀单标量严格劣者可删除。精确一般是 O(n²2^n) 时间量级的 subset DP，空间 O(n2^n)；窄 beam 宽 W 条件下一轮至多 O(n²W) 扩展（若为每候选重新求界、排序、复制 bitset，要另外计费），迭代加宽至精确依然指数。本文研究早已探索 beam 和前缀去重，**不建议再调 beam 参数**。可以迁移的是廉价/昂贵界的有条件双阶段调用、新节点先计算真实预算与松弛损失、有限内存的历史证明标签。新问题用三维单调 Pareto（G↑、R↓、C↓）或经证明的非线性等价标签，不能沿用单标量前缀。特别注意该论文区分已记录前缀与已充分探索前缀，启发式重启时不能因以前存过相等前缀便把本轮搜索直接删空。实现难点是证明历史状态指向有效代表，账单的未来增量固定已访问集合后相同，当前预算仍需独立执行。选择更紧界应比较每毫秒的可用解/证书收益，而不是节点数下降。

### B. Gouveia & Ruthmair (Computers & Operations Research 63, 2015), Load-Dependent and Precedence-Based Models for Pickup and Delivery Problems

[DOI 10.1016/j.cor.2015.04.008](https://doi.org/10.1016/j.cor.2015.04.008)，[作者原文 PDF](https://mario.ruthmair.at/wp-content/papercite-data/pdf/gouveia2015.pdf)，Sec.6、7、Table 7。将带载重的多商品问题转为带前驱的单商品问题，使用位置/载重分层图、前驱路径与交替割，由最小割分离部分有效不等式。SOP 部分为单核 Xeon E5540/E5649 2.53GHz，8GB，CPLEX12.6，预算一天而非4秒。上表说明低前驱比例恰恰能由该方法全证（165秒、1101秒）；强约束的500题则仍慢于ECAI2020廉价搜索。作者亦指出某些大图分离成本太高，应跳过相应不等式。

**迁移及复杂度：** 本题已用双指派和 rank/position 层，读取此文应重视序列必经跨割、位置/费用共同状态、对稀疏转移图分离而非整个稠密 O(n³) rank 弧集合。全层 n×n 节点 O(n²)，相邻层任务对 O(n³) 弧 = n=500时约1.25亿，即使每条仅4字节也超256MiB。载重/账单整数维会更大且伪多项式。多项式 min-cut 只证明某条松弛不等式分离可算，MILP B&B仍无多项式保证。建议只对已从窗/前驱证实存在稀疏层结构的图做分离，先压缩允许弧，再考虑局部/按需加载；必须证明松弛包含所有合法原问题解，不能把受限图的证书冒充全局证书。

### C. Helsgaun (2017), An Extension of the Lin-Kernighan-Helsgaun TSP Solver for Constrained Traveling Salesman and Vehicle Routing Problems

[作者报告 PDF](https://keldhelsgaun.github.io/LKH/LKH-3/LKH-3_REPORT.pdf)，[作者官方主页](https://keldhelsgaun.github.io/LKH/LKH-3/)，Sec.2、4。报告列出的163个 SOP 实例中9个改善当时历史最好值，150个追平，4个更差。它是启发式，不自带全局证明。ECAI2020原文指出其用于构成 SOPLIB 比较值的 LKH3 实验每题达100,000秒，并非几秒；作者报告的质量统计不提供均一4秒条件。最新官网信息不可替代2017/2023真实可对照条件。

**迁移及复杂度：** 有向问题转成对称增广图，变深度 k-opt 与候选邻域，违反约束由惩罚评估。使用 predecessor/windows 过滤候选集可降低非法邻接数量；用可撤销块与弧差维护真实 G/R/C（整条反转的有向弧不能只更新端点），仅接受合法且真实分更优的输出。固定 k 全枚举 O(n^k)；固定候选数 c 和最大深度 k 的搜索树简单估计 O(n c^k)，每候选的约束检查和费用维护另计，不能把整个 variable-depth 求解器说成该复杂度的精确算法。组块变化费用可由累计资源的双线性公式计算，然而前驱交叉约束与窗口位置需要独立证明。成熟宽窗分支已有众多本地优化，值得测试的是结构性候选图与跨盆地大块组合，不是照抄 LKH 或重复调温度。官网代码许可非商业研究用途；本轮未读取/复制任何外部函数。

### D. Ciré & van Hoeve (Operations Research 61, 2013), Multivalued Decision Diagrams for Sequencing Problems

[DOI 10.1287/opre.2013.1221](https://doi.org/10.1287/opre.2013.1221)，[作者原文 PDF](https://www.andrew.cmu.edu/user/vanhoeve/papers/mdd_sequencing.pdf)，Sec.10.4、Table 1。16 个 TSPLIB SOP 实例，1800秒，宽最多2048，与 CPO 基准对比。新关闭 p43.2 (279.18s)、p43.3 (177.29s)、ry48p.4 (96.91s)；低约束实例如 p43.1/ry48p.1 其他 MILP 方法更快。它的贡献是有效的宽限松弛/约束传播，不是主张500题秒级精确。

**迁移及复杂度：** exact MDD 可以指数大；有限宽 W、n层、每节点至多 n 标签的简单存储上限 O(n²W) arcs，状态合并/传播需要另外计费。受限 DD 是可行解的子集，松弛 DD 是可行集的超集。前者不能证明全局上界，后者不能直接产生合法路径（合并可能丢失唯一性）。本项目 FAST 的“支撑图→真分精确检查”可以把合并失真仅用于上界，再用原始 DAG 的真实可达状态重建；这已经超越一般只微调束宽的做法。必须保持状态/代价包络方向正确，不能只保留在某固定切线上的受支持路径。

## 3. 第二等级：高度相关，但实验条件与本项目时间或证据粒度不同

### E. Jamal, Shobaki, Papapanagiotou, Gambardella, Montemanni (IEEE SSCI 2017)

[DOI 10.1109/SSCI.2017.8280805](https://doi.org/10.1109/SSCI.2017.8280805)，[大学出版物记录](https://iris.unimore.it/handle/11380/1177202)，及前作 Shobaki & Jamal (2015) [DOI 10.1007/s10589-015-9725-9](https://doi.org/10.1007/s10589-015-9725-9)。新动态 Hungarian 松弛 + 局部搜索支配，TSPLIB/SOPLIB/COMPILERS 上报告终点 optimality gap 0.217/0.122/0.004，关闭5题。此处依据作者机构摘要；未拿到正文时间表/单位，故不能解释为百分数，也不能给出可靠的绝对 4s 速度。

**迁移：** 这是直接支持 V11 增量双指派构想的已发表 precedent。初始稠密 LAP O(n³)，父节点固定一条匹配产生单次增广最坏 O(n²)；双指派若每一步只有 O(1) 次更新，沿一个 n 步构造的工程复杂度约 O(n³)，并非原问题精确复杂度。每个后继的 reduced cost 费用可将替代路径损失同时算出，继承对偶需验证可行性；若候选固定导致多行/列和桶价格变更，则转为批更新或重算。局部搜索支配在标量 SOP 安全，在本题只有同集合、末任务以及后缀账单上下文等价，G/R/C 的严谨支配才安全。不可简单以固定代理变优剪枝。同样必要的是内存表的安全淘汰：遗忘删标签只会少剪而不应假证，但若状态被标记为已关闭又丢了完整代表路径，则要重新证实。

### F. Gonggiatgul, Shobaki, Muyan-Özçelik (JPDC 172, 2023), A parallel branch-and-bound algorithm with history-based domination and its application to the sequential ordering problem

[DOI 10.1016/j.jpdc.2022.10.007](https://doi.org/10.1016/j.jpdc.2022.10.007)，[期刊开放页面](https://www.sciencedirect.com/science/article/pii/S0743731522002167)。32线程、单题一小时，medium SOPLIB/TSPLIB 相对于串行基线的几何平均加速72/20倍，最大285倍；新增解出12个困难实例。重启动机器、并行历史支配、内存管理是关键。可靠的原文数据是**并行结果**，不能除以32当作串行 4.3s 速度。

**迁移：** 在单核心预算内的删冗历史表、按低成本估计序列的优先级恢复、及时更新 incumbent；不复制并发组织。若一项昂贵双指派/证书求值超过全部时限，即使节点减少许多倍也没价值。优先队列 O(log M) push/pop，历史 key 约 O(n/word) 散列，精确三维标签仍可指数增长；256MiB 要字节预算和降级策略。在线候选用完时必须输出已校验的 incumbent。

### G. Gonggiatgul, Shobaki, Normington, Muyan-Özçelik (ICPP Workshops 2023), Combining a Parallel Branch-and-Bound Algorithm with a Strong Heuristic to Solve the Sequential Ordering Problem

[DOI 10.1145/3605731.3608929](https://doi.org/10.1145/3605731.3608929)，[NSF全文 PDF](https://par.nsf.gov/servlets/purl/10463085)，Tables1–3。AMD Threadripper 2990WX 32核心/128GB，32线程，其中1线程执行 LKH，其余 B&B，共享 incumbent。medium SOPLIB 对纯B&B几何平均1.19倍、对LKH 10.17倍；后一个对照在21题中仍有5题更慢。hard SOPLIB 相对 B&B 的最大弧费用改善22.11%、相对 LKH 最大90.48%，但属于另一预算和目标，不是本题分数；TSPLIB上 LKH常更快。

**迁移与复杂度：** 证据支持“成熟原始可行路线构造器 + 能原样回退的结构精确改善器”，这正是 V14已有狭窗组合方向，不必重做并行版。单线程可以串行分配固定比例时限或者基于实际结构资源门槛选择，禁止事后看最佳分配。复杂度为两子算法与交换见证的开销之和，最坏原问题仍指数。主要评估应报告被选中路径和失败/超时回退、与成熟直通同一轮的实际 delta，区分“证书更多”与“分数更高”。无论共享的 incumbent 来自何种代理，都必须经过原题预算与真分校验。

## 4. 第三等级：参考但非本轮优先

- Skinderowicz (2017), An improved Ant Colony System for the Sequential Ordering Problem, [DOI 10.1016/j.cor.2017.04.012](https://doi.org/10.1016/j.cor.2017.04.012)。增强 ACS 与 SA、本地重排；2020论文用于比较的版本每题30×600秒。稠密蚂蚁构造一轮 A 条路线典型 O(A n²)，另加邻域改进，无原问题精确性。此前项目已充分实验 SA/LNS/Gibbs，故不推荐再耗费时间。
- Khachai, Sadykov, Battaia, Khachay (2023), Precedence constrained generalized traveling salesman problem: Polyhedral study, formulations, and branch-and-cut algorithm, [DOI 10.1016/j.ejor.2023.01.039](https://doi.org/10.1016/j.ejor.2023.01.039)。PCGTSP按簇选节点且前驱约束，研究多面体和 facet 不等式；可启发组块跨割，但不同问题、没有4秒SOP结果。若组块是本题的强制选择才可安全加入对应约束，更多一般 MILP 变量会超限制。

## 5. 对 FAST 原型的立即可执行建议

1. **先测团块结构的可用性，不调整权重。** 从87道已公开开发题清单 `bench_roots.csv` 中按真实结构分层，位置窗宽、前驱密度、可行集合/末节点状态数与预算余量分开，不把窗宽30%误作SOP 30%前驱。对于全窗/稀前驱，保留成熟快速可行解；对多链窄窗，如果状态总数小且由原输入精确生成，使用按需结构精确。
2. **强界的价值必须由实际时钟确认。** 在不改变冻结旧程序的情况下，开发消融同一输入/同一初始见证，直接测廉价结构界、增量匹配界、条件资源界的 (t_{root}, t_{node}, N_{expanded}, N_{labels}, t_{first_legal}, t_{best}) 与真实分 delta。单独列出离线给定见证的“改善器潜力”和含本次实跑构造成本的“端到端收益”。前者不能冒充正式评分。
3. **执行一项通用性否证。** 如果某算法在35常规、长链宽窗与窄链开发的其中一类没有时间内改善，解释是否因可达集指数展开、不可支持最优、预算紧或强界/调用成本；不得仅以理论上界下降判定突破。保持安全快速退化到普通成熟分支。
4. **正式盲测流程不变。** 所有新候选参数及可执行依赖先冻结并记录SHA，再生成独立随机样例。在同一 CPU 配置、4.30秒外部限时、256MiB限制，两轮反序、相同种子，失败0分，全部输出独立按整数费用和高精度重算。旧三组盲测已经公开，不得用于新方案参数选择后再标“盲”。

实际实验基础由 `bench_roots.py` 独立审计：87根输入、537历史执行全部合法，见 `bench_roots.log`；`bench_score.py` 为各路共享只读重算器。没有在本轮自行生成一套外部 SOPLIB 成绩，没有宣称超越任何论文速度；所有上述算法复杂度是明确假设下的推导或标准松弛复杂度，而非论文承诺本题多项式精确。
