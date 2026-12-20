# 论文检索：从结构取得搜索空间，而不是只加宽束

检索覆盖 SOP/前驱 ATSP、TSPTW、决策图、动态指派与灵敏度、Lagrangian/QAP/RLT、定价路径和组合邻域。以下是最可迁移的一手资料。复杂度列指推荐迁移步骤，除明确说明外不是原论文的统一定理。

| 论文 | 思想及适用条件 | 迁移、复杂度与难点 |
|---|---|---|
| [Ascheuer–Escudero–Grötschel–Stoer，SOP Cutting Plane](https://epubs.siam.org/doi/10.1137/0803002) | 带前驱的 Hamilton 路径；用有效不等式排除不可能的顺序结构。 | 先给真子环或不相容邻接锁做局部切割，检测单环 (O(n))，而非把全部 LP 放进 4.3 秒。需区分原任务 rank 与松弛 AP；费用非线性和预算不是普通弧费用。 |
| [Dumas–Desrosiers–Gélinas–Solomon，Optimal TSPTW](https://pubsonline.informs.org/doi/10.1287/opre.43.2.367) | 排除不可能的状态或转移后做时间窗精确 DP，前提是真旅行时间和窗模型。 | Astra 单位排名使 Hall/EDF 完成器更特殊、更便宜。聚合为变长片段后不能直接套用单位 Hall；一般状态数仍指数。 |
| [O’Neil–Hoffman，实时取送货旅行商决策图](https://optimization-online.org/wp-content/uploads/2018/10/6853.pdf) | 有限宽图、指派对偶与短时搜可行解；纸面硬约束取送配对。 | 只将 AP 对偶作为搜索组件。限宽图构造可近似随宽度线性，但每层有 (O(Wn)) 潜在转移，附加真约束检查。V11 已读过，不再重复普通限宽束。 |
| [Libralesso 等，Tree Search for SOP](https://arxiv.org/abs/1911.12427) | 比较深搜、有限偏差、引导优先队列和状态去重。 | 同机测完整解质量、节点/秒、首解时间。标量支配只能移植到同图的线性目标；真实预算及非线性需 Pareto。全量路径最坏指数。 |
| [Bergman–Ciré–van Hoeve–Hooker，Discrete Optimization with DD](https://www.cs.cmu.edu/afs/cs/academic/class/15780-s16/www/BergmanEtAL.ijoc16.pdf) | 限宽松弛图给安全界，用精确前沿作为分叉切集。 | 用少量精确前缀/冲突生成子问题；可行解生成的截断不等于可发证的松弛。产生的搜索树没有多项式上限。 |
| [Dynamic Discretization Discovery for TDTSPTW](https://optimization-online.org/2018/05/6640/) | 用局部细化替代一次构造完整时间展开图。 | 模式与真实前缀冲突时只细化涉事累计起点桶。要保留每桶对真值的向外极值，细化轮数和重算时间不保证。 |
| [Volgenant，Assignment Sensitivity](https://doi.org/10.1016/j.ejor.2004.09.015) | 把条件匹配代价化为最短路径。 | 单固定行/列只需两棵稠密最短路树 (O(m^2))，不重建全对最短路。改变桶价等全矩阵更新不在此保证内。 |
| [Jonker–Volgenant，Improving the Hungarian Algorithm](https://www.sciencedirect.com/science/article/pii/0167637786900738) · [Mills-Tettey–Stentz–Dias，Dynamic Hungarian](https://publications.ri.cmu.edu/the-dynamic-hungarian-algorithm-for-the-assignment-problem-with-changing-costs) | 约化费用、最短增广路和可行对偶；修改时撤出失效匹配并修复。 | 稠密根 (O(n^3))，单增广 (O(m^2))，变 (k) 个失配最坏 (O(km^2))。禁格用独立哨兵，避免同一个大罚数与真权混算。 |
| [Murty，Ranking Assignments](https://doi.org/10.1287/opre.16.3.682) · [Carpaneto–Dell’Amico–Toth，CDT](https://iris.unimore.it/handle/11380/770497) | 有序包含/排除分区，ATSP 指派覆盖及子环分支。 | 发现弧和槽不一致时分成禁弧、强制弧且禁当前槽、强制弧及两个相邻槽；互斥全覆盖。每次禁匹配边 (O(m^2)) 可增量修复，但可能分支指数。V12 已实现任意弧方向，不应作为单独大规模重复实验。 |
| [Karp，ATSP Patching](https://doi.org/10.1137/0208045) | 先求环覆盖，再换边合环；论文有特定随机模型。 | 按全序真账单和窗重新验证合环。稠密朴素合环 (O(n^3))；不沿用随机模型的得分推断，且与高质量锚应分开测。 |
| [Li 等，QAP Lower Bounds](https://www.mauricio.resende.info/doc/qapbnd.pdf) · [Adams 等，Level-2 RLT Bound](https://www.sciencedirect.com/science/article/pii/S0377221706003390) | 以条件成本形成线性指派界，或提升成对/三重关联。 | 仅对低约化损失弧和违反一致性的少量模式保留高阶结构。通用成对占用项最高 (O(n^4))，三重 (O(n^6))，不适合直接展开。 |
| [Fisher，Lagrangian Relaxation](https://doi.org/10.1287/mnsc.27.1.1) | 用非负价格分离耦合，最大化中的合法松弛项取正确符号。 | 对真子集加入 (lambda(|S|-1-sum_{i,jin S}x_{ij})) 有效，但额外定价一般须重新求解受影响的指派；优先检查真实路径恢复率，不以根界差作得分。 |
| [Barnhart 等，Branch-and-Price](https://doi.org/10.1287/opre.46.3.316) · [Feillet 等，ESPPRC](https://doi.org/10.1002/net.20033) · [Righini–Salani，RCESPP](https://doi.org/10.1002/net.20212) | 用带资源、元素性和状态空间松弛的定价路径生成列。 | 将高质量片段而非完整路线作为候选列，保持端点、长度、预算标签。跨片价依赖已置集合；精确定价最坏指数。未证完整的列筛选不能给全局安全界。 |
| [Balas–Simonetti，Restricted TSP DP](https://doi.org/10.1287/ijoc.13.1.56.9748) · [Pacheco 等，Exponential-Size Neighborhoods](https://arxiv.org/abs/2107.05189) | 受限顺序或嵌套换边，在结构邻域内高效求解。 | 不复制论文的特定 (O(n^2)) 运输结论。保骨架相对顺序、任意插 (k) 个暴露任务时单切线约 (O(nk^22^k))；若用真实预算与 Pareto 标签，额外标签数可指数。 |
| [Vidal，HGS-CVRP](https://github.com/vidalt/HGS-CVRP) · [DIMACS 控制器规则](https://dmac.rutgers.edu/index.php/download_file/view/255/312/) | 种子、求解器内部时钟和外部裁判分离。 | 本轮同机配对、AB/BA、每核单线程。HGS 是协议参考，不是本题基线；墙钟算法固定种子并不等于完全可重复。 |
