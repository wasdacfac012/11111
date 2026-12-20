# Astra V12：运输指派、拉格朗日分解和整数优化文献检索（Agent 2）

检索于本轮实际调用联网学术/网页检索，使用摘要、出版社页面、公开论文 PDF。以下只复述与本题有关的思想，不复制外部解题函数。不将论文中其他题型的结果冒称本题实验。链接保留用于复核；没有读取到全文者注明依据为摘要或可见节选。

## 1. 指派灵敏度：强制边损失并非新定理，而是可复用的已知算法

- A. Volgenant, *An addendum on sensitivity analysis of the optimal assignment*, EJOR 169(1), 338–339 (2006). DOI: [10.1016/j.ejor.2004.09.015](https://doi.org/10.1016/j.ejor.2004.09.015)。[出版社摘要及引言、Hard dual values 节选](https://www.sciencedirect.com/science/article/pii/S0377221704006228)。
- 对最小化线性指派，定义 hard dual value 为强制指定格后的最优值增量。短路法在固定一行时 O(n²)，全量 O(n³)，无需 n² 次重新 Hungarian。这一结果与 V11 第五节的交替环损失公式相符。
- 适用条件：允许格组成二分图，已有最优完美匹配与可行对偶，禁止格可视作无穷；距离非负。任何指定格的替代匹配和旧匹配之差分解为交错环。最短含指定格的环提供真实机会成本；其余互不相交环损失非负。
- 迁移：双指派 arc/slot 子问题对同一候选各做一次定向短路，取得所有候选损失；随后继承匹配和对偶。难点：若条件上界重新计算了未定部分的矩阵边值，原继承对偶可能不再可行，因此需要重优化或只保留原矩阵边上界。最优剩余匹配不是原路由问题的最优完整路线。

## 2. 二次指派与 RLT / GLB

- W. P. Adams, M. Guignard, P. M. Hahn, W. L. Hightower, *A level-2 reformulation–linearization technique bound for the quadratic assignment problem*, EJOR 180(3), 983–996 (2007). DOI [10.1016/j.ejor.2006.03.051](https://doi.org/10.1016/j.ejor.2006.03.051)；[出版社摘要和引言](https://www.sciencedirect.com/science/article/pii/S0377221706003390)。
- 逐层引入赋值乘积变量和由原行列等式乘变量产生的约束，获得越来越强的 LP 外松弛；论文利用分块拉格朗日松弛处理 RLT1 并实现 RLT2，再嵌入穷举树。
- 本题可写精确 QAP：二元 X_{it} 表示任务 i 在时刻 t。收益风险只依赖相邻位置的 X_{it} X_{j,t+1}；费用依赖 t<u 的 X_{it}X_{ju}，其系数是秩一 o_i p_j。把相邻事件与位置事件链接，是 RLT1 的结构化轻量版本。完整 RLT1 二次变量最坏 O(n⁴)，RLT2 更大，N=500、256MiB 明显不可行。只在少数强冲突弧上增加乘积一致性或以任务质量/累计量桶降维才可能实用。
- Y. Li, P. M. Pardalos, K. G. Ramakrishnan, M. G. C. Resende, *Lower bounds for the quadratic assignment problem*, [公开 PDF](https://www.mauricio.resende.info/doc/qapbnd.pdf)。旧记录已有引用，不能把它作为本轮新发现。GLB 固定 i→t 后对其与其他格的交互做最优条件指派，再做外层指派；Koopmans–Beckmann 特殊结构可在 O(n³) 生成界；一般朴素 n² 个 LAP 需 O(n⁵)。当前位置窗使普通排序式条件界更复杂，本题星形费用松弛已有同类思想，不优先重做。

## 3. 拉格朗日分解与 primal 恢复

- M. Guignard, S. Kim, *Lagrangean decomposition: A model yielding stronger Lagrangean bounds*, Mathematical Programming (1987), [DOI](https://doi.org/10.1007/BF02592954)，[文摘及数学评论](https://portal.mardi4nfdi.de/wiki/Lagrangean_decomposition%3A_A_model_yielding_stronger_Lagrangean_bounds)。分解通过复制变量，在两组约束中分别保留一个子系统，然后松弛副本一致性。适当优化后的分解界至少与只松弛一组约束的对应界一样强；严格强化有额外条件，不能保证所有实例都有提升。
- 双指派是此技术的特殊实例。Arc 与 slot 变量的桶一致性价格相消，但两个整数最优子解并不必然一致。应测量原始-对偶差距及冲突量，而非只看对偶值。松弛最优解的组合是搜索建议，不代表可行路线。
- F. Barahona, R. Anbil, *The volume algorithm: producing primal solutions with a subgradient method*, Mathematical Programming 87, 385–399 (2000), [DOI](https://doi.org/10.1007/s101070050002)，[可见论文摘要](https://www.researchgate.net/publication/200035242_The_Volume_Algorithm_producing_primal_solutions_with_a_subgradient_method)。方法对分解中的 primal 子解做迭代聚合，兼顾对偶价格与近似 primal LP 解；可视作快速近似 Dantzig–Wolfe。迁移：保留每轮最优 arc/slot 匹配的加权边际作为候选弧/排名置信度，而非仅保留最佳对偶价格。即使加权平均近似满足一致性，也只是分数解，必须额外处理硬前驱、窗和预算。本轮旧代码已经使用熵平滑，继续微调边际训练不是优先级。

## 4. ATSP 环补缀

- R. M. Karp, *A Patching Algorithm for the Nonsymmetric Traveling-Salesman Problem*, SIAM J. Comput. 8(4), 561–573 (1979), [DOI](https://doi.org/10.1137/0208045)，[作者公开技术报告](https://digicoll.lib.berkeley.edu/nanna/record/134810/files/ERL-m-78-2.pdf?registerDownload=1&version=1&withMetadata=0&withWatermark=0)。
- 先最小费用环覆盖，再将环连接成巡游，随机独立均匀费用下有随着规模增大而趋于最优的概率性质，计算时间与一个指派相当。这不是任意代价、窗口或预算情况下的近似保证。
- 本题迁移：弧匹配直接提供有序片段。将片段收缩，窗口交集与先后关系在块图上传递；精确聚合 o,p,内部费用和内部收益风险。Agent 1 已实现块收缩方向，Agent 2 避免重复；转为位置指派空间的交换环融合（见 fusion_report）。注意两种“环”不同：Karp 是任务弧环覆盖，本轮 fusion 是两个位置完美匹配的对称差交替环。

## 5. 列生成、资源约束最短路与状态逐步加强

- C. Barnhart, E. L. Johnson, G. L. Nemhauser, M. W. P. Savelsbergh, P. H. Vance, *Branch-and-Price: Column Generation for Solving Huge Integer Programs*, Operations Research 46(3), 316–329 (1998), [DOI](https://doi.org/10.1287/opre.46.3.316)，[作者公开稿](https://www2.isye.gatech.edu/people/faculty/Martin_Savelsbergh/publications/or46b.pdf)。用隐式定价只生成可能改善限制主问题的列，嵌入分支时可获整数证书；定价可能仍 NP 困难。迁移：把实际可行短路径片段当列，用覆盖、位置或区间约束组织全局；真实成对账单跨片段不独立，不能直接使用 VRP 的可加路线利润模型。需扩展累计资源和前驱交接状态；N=500 时完整 LP 框架不适合 4.3 秒，但候选生成思想有用。
- G. Righini, M. Salani, *New dynamic programming algorithms for the resource constrained elementary shortest path problem*, Networks 51(3), 155–170 (2008), [DOI](https://doi.org/10.1002/net.20212)，[公开稿](https://air.unimi.it/bitstream/2434/5590/2/rcespp2.pdf)。结合双向标签与资源界，提出 decremental state-space relaxation (DSSR)：先忽略部分 elementarity 资源，发现重复访问后增补约束；逐步趋向精确而非固定宽度截断。迁移：暂不记录所有任务，但对出现重复的任务或关键先后组合逐步增加 visited 位；松弛状态也必须有保守费用和风险界。在完整状态恢复时最坏仍指数；增补规则必须禁止已识别假解。
- R. Baldacci, A. Mingozzi, R. Roberti, *New Route Relaxation and Pricing Strategies for the Vehicle Routing Problem*, Operations Research 59(5), 1269–1283 (2011), [DOI](https://doi.org/10.1287/opre.1110.0975)，[公开论文](https://backend.orbit.dtu.dk/ws/files/102382508/New_Route_Relaxation_and_Pricing_Strategies_for_the_Vehicle_Routing_Problem.pdf)。ng-route 对每个末端任务只跟踪某个邻域中相关已访问节点，适合作定价松弛，随后用可信的 reduced cost gap 筛除不可能入最优解的路线。迁移：本题可以以强相邻边和强前驱关系定义记忆邻域，收紧重访松弛，但预算中的累计 o 若允许重访必须另行证明界。记忆 k 位 + 离散资源 R 会使状态数近似 O(n*2^k*R)，不能假称无指数复杂度。

## 6. 最优运输

- M. Cuturi, *Sinkhorn Distances: Lightspeed Computation of Optimal Transport*, NeurIPS 2013, [全文入口](https://proceedings.neurips.cc/paper/2013/hash/af21d0c97db2e27e13572cbf59eb343d-Abstract.html)。在运输代价上加熵正则，用矩阵交替行列缩放求边际一致的平滑运输。每次稠密缩放 O(n²)；迭代数依精度、正则参数、条件数而变。适用正权运输核和可实现边际；零、禁止格、低温下需数值慎重。它不能强制 Hamilton 路径、先后及预算。V11 已经探索熵正则，不建议单独重复此方向。

## 7. 本轮最直接的新增迁移：FAQ 与可行交换环融合

- J. T. Vogelstein et al., *Fast Approximate Quadratic Programming for Graph Matching*, PLOS ONE 10(4), e0121002 (2015), [原文，开放获取](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0121002)，[全文 PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4401723/)。把图匹配写作 QAP，放松至双随机多面体，采用 Frank–Wolfe 线性化和精确一维步长，最后投影为排列。固定迭代数时 O(n³)，不保证全局最优。论文对其他数据集的结果不能外推本题。
- 本题的特殊结构允许更低复杂度的目标和梯度：邻接只在相邻列，账单二次项是任务输出/输入单价的两个秩一向量。因此保留由少量排列构成的稀疏双随机矩阵，梯度 O(k n²)，每个线性子问题仍用 Hungarian O(n³)。前驱用当前合法排列选择分割点，得到一个始终合法的匹配面；周期切换不破坏这个性质。对两个合法匹配的交错环做融合，任意交换环子集均保持位置一一匹配；收益、风险、费用精确变成交换环选择变量的二次函数。小环数可枚举所有子集并以原非线性公式和硬预算选最优。该枚举只在指定两个匹配的融合空间内精确；完整搜索仍指数。这是 Agent 2 独立实现的 AstraFusion.cpp 的核心。
