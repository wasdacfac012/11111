# 从顺序排序、不可行路径割到有冲突的指派

本次在 Optimization Online、Crossref 在线检索，用作者机构、arXiv 和 Optimization Online 的 PDF 查阅原文。有效检索包括 [sequential ordering problem](https://optimization-online.org/?s=sequential+ordering+problem)、[traveling salesman time windows](https://optimization-online.org/?s=traveling+salesman+time+windows)、[conflict graphs](https://optimization-online.org/?s=conflict+graphs)、[dynamic discretization discovery](https://optimization-online.org/?s=dynamic+discretization+discovery)。常规搜索遇到频控后改用上述论文索引。下文的复杂度除明确标为原文外，均按本题拟议实现推算。文中 n 为任务数，m 为直接前驱边数，E 为可用后继边数，w 为机器字长。未复制外部求解器代码。

## 1　把多重过割需求传回指派

[Letchford、Salazar-González，Stronger Multi-Commodity Flow Formulations of the (Capacitated) Sequential Ordering Problem](https://optimization-online.org/wp-content/uploads/2015/05/4924.pdf)，2015 年稿，第 4 节定理 9、命题 4。用有向前驱关系作商品，投影流一致性后得到广义加强有向割。对不可比任务 i、j，经过 i 时尚未访问 j 与经过 j 时尚未访问 i 只能恰占一个，可抵消两个独立流的矛盾方向。原模型固定起止点，目标是可加弧费。Astra 可加两个不计分的虚拟首尾。沿前驱链经过一个区域多次，真实顺序必须在相应时刻穿过区域边界。此性质与目标无关。

**直接可用的推导。** 令 S 为任意真任务子集，首尾都在其外。给每个前驱边 p→q 权重 [p∈S 且 q∉S]。在前驱图上求最大权路径 D，值为 k。若 k>0，令 t 为第一次跳出时的起点，h 为最后一次跳出的终点。把 S 的候选出边中尾或头在 t 的严格祖先集或 h 的严格后代集中的边排除，剩下的集合记作 F。任何完整合法路线至少使用 F 中 k 条边。

证明。D 中每个 p→q 跳出在真实排列中对应区间 [pos(p),pos(q)]，区间内至少有一次 S 向外的相邻过渡。不同跳出的过渡边不能重合。所有这些过渡都在 t 与 h 之间，所以被排除的端点不会涉及这些过渡。只用直接前驱边计算 D 已有效，加入窗口能严格推出的先后关系时须保证这些关系对全部可行排列成立。

**加入对偶。** 对最大化弧权的指派，给 F 内每条边加非负价格 λ，同时从根界扣 kλ；任何合法解的新值均不会低于旧值，重算最大指派得到有效上界。多个重叠割可以这样同时定价。若直接利用既有非负约化费用，则取 F 中 k 个不同尾的行最小残差之和，与 k 个不同头的列最小残差之和取大；与其他可能重复收费的界仍取大。单个 S 最长路 O(n+m)，端点位集与弧检查 O(E+n⌈n/w⌉)，用线性选择取 k 项。最坏 S 有 2ⁿ 种。可先从 AP 循环、低残差簇及其小并集中产生 S。难点在于零价边多时朴素残差常为零，重新定价的实际代价也可能大于收益。比只要求连通的割更具体，依赖于前驱链是否往返。V15 的多商品链流已做过，优先验证这一投影的增量。

## 2　从相邻冲突到不相邻片段互斥

[Ascheuer、Fischetti、Grötschel，A Polyhedral Study of the Asymmetric Traveling Salesman Problem with Time Windows](https://www.zib.de/userpage/groetschel/pubnew/paper/ascheuerfischettigroetschel2000.pdf)，Networks，2000，式 (2.6)、定理 4.9。即使若干无公共点路径各自可行，全部以任意顺序串联都迟到时，其内部弧也不能全取。原定理依赖旅行时间三角不等式。Astra 用连续排名直接重证。片段 B 长度 ℓ，任务 j 在片段偏移 d，开头合法区间为 [max(L_j−d), min(R_j−d)]。块 A 先于 B 的必要条件是 A 的最早起点加上长度不超过 B 的最迟起点，并且不存在 B 中任务必须早于 A 中任务的关系。反方向同理。两序皆被否即可产生联合禁配。保留 k 个片段时，以子集为状态保存最早完成位置，允许空隙，未约束散点只作为可能填充物。每次放入前驱块已齐的块，向右等到最早开放，若超出该块最迟起点则失败。相同已放集合下更早完成总能等待到后来者的位置，在这一松弛中只留最早值有效。时间 O(k2ᵏ)，空间 O(2ᵏ)，先用 O(n²⌈n/w⌉) 级别的位集可达性预处理。若终态失败，可证明这些锁不能共存。成功仍可能被散点窗口、预算或其他资源否决。旧 bandcut 方案只在局部重排内分离短路径，本式可对远隔片段同时作全局必要条件。

[Darmann、Pferschy、Schauer、Woeginger，Paths, Trees and Matchings under Disjunctive Constraints](https://optimization-online.org/wp-content/uploads/2009/10/2422.pdf)，第 6 节定理 11。为每个候选边建立顶点，不能同时被选的边之间连冲突边。一般最大匹配加入互斥约束，即使互斥图各分量只是一条边也已强 NP 困难。该结论针对论文给出的图类，无需假设 Astra 每个特殊子类都同样困难。这里利用已证冲突 F，令锁事件 y_j∈{0,1}，加入 Σy_j≤|F|−1。若锁为单弧，可给 F 内弧权减 λ，指派上界另加 λ(|F|−1)，λ≥0；复合片段改用全部内部必选弧的并集。一次完整定价与稠密重匹配 O(Σ|F|+n³)。直接建全部弧对表需 O(E²)，在线只按发生的冲突存储。启发式失败不生成全局禁配。仅当冲突条件依赖的前缀锁也包含在证书内，才能跨分支复用。

## 3　让表示精度由真实矛盾决定

[Dash、Günlük、Lodi、Tramontani，A Time Bucket Formulation for the TSP with Time Windows](https://optimization-online.org/wp-content/uploads/2009/11/2452.pdf)，2009 年稿，第 2.4、3、5.2 节。按节点把时间窗分桶，部分松弛中入弧到达时刻与出弧出发时刻可能不一致。用 LP 活跃流量决定哪些桶值得再细分，专门减少负等待。Astra 可把任务 i 的可行排名与累计生成量分开，先记录强制弧 i→j 在每个位置要求的资源范围，若进入和离开 i 的支持范围无交，沿断点细分。每任务至多 b 桶，朴素弧模式 O(Eb²)；有序区间平移时可双指针扫描到 O(Eb) 个相交模式。变量多时 LP 求解超出时限，不能把单个最佳桶当作该任务唯一可用桶。已有 AstraJoint 累计量分桶和 V15 自适应上界意味着只换桶宽难有新意。

[Vu、Hewitt、Vu，Solving the Time Dependent Minimum Tour Duration and Delivery Man Problems with Dynamic Discretization Discovery](https://optimization-online.org/wp-content/uploads/2020/09/7998.pdf)，引理 1、2，算法 2、3。论文从不完整时间展开网络获取松弛，验证还原并在不一致处加入节点，同时可从不能回放的子序列生成修复子问题。其终止条件涉及真实出发、等待和节点，不可照搬到没有等待的整数排名。Astra 可把一条拟议路径逐段回放，用排名平移和累计量平移找到第一个不一致位置；对相同弧前后的两个实体桶只细分冲突侧。给定路线回放 O(n+m)，论文附录算法 3 的子序列枚举 O(n²)。单次回放不解决新的整数子问题，完整细化仍可能指数。要严格发证，须保留每个原可行解的表示，模式互斥只对被证明的那组桶有效。

## 4　限时原始解、最优性证明和双向拼接

[O’Neil、Hoffman，Decision Diagrams for Solving Traveling Salesman Problems with Pickup and Delivery in Real Time](https://optimization-online.org/wp-content/uploads/2018/10/6853.pdf)，第 3–4 节。低宽决策图提供早期解，被截下来的节点另入队，在进入新的局部图时才运行指派推断及约化代价过滤。取送配对的状态可行性不覆盖这里的硬预算。每层保留 W 个状态，每个最多 d 个动作，一张简化图约需 O(nWd) 次转移，另计排序、标签和指派。全队列可能指数增长。Astra 可仅对出队且有明确冲突的根做增量重配，避免每个前缀承担两次稠密匹配；若丢队列，不能再以图内穷尽声称原题最优。V12 已试过一般增量重配，单纯恢复该步骤不足以解决相容性。

[Libralesso 等，Tree search algorithms for the Sequential Ordering Problem](https://arxiv.org/pdf/1911.12427)，2019，Prefix Equivalence 与算法 2。历史等价以前缀已访问集合和末点作键，可加费用下只保留最优前缀，反复以更大宽度探索。Astra 中同键意味着同后续位置、同累计生成量和同前驱资格；预算余量、累计风险和收益仍会不同。稳妥的基本删除条件是一方账单与风险均不高、收益不低。单标量 Held–Karp 转移 O(n²2ⁿ)，Astra 的同键标签数量可能再指数增长。等价键必须逐字比对，不能仅靠哈希；以切线最优代替严格支配会漏解。

[Jing-Quan Li，A Bi-directional Resource-bounded Dynamic Programming Approach for the Traveling Salesman Problem with Time Windows](https://optimization-online.org/wp-content/uploads/2009/03/2270.pdf)，第 2.2–2.3 节。正反向各自延展，在中间节点检查资源与任务覆盖。论文强化支配用到三角不等式，本题的收益与风险无此保证。Astra 改在两个任务之间拼接。左集合 S，右集合 T 恰为补集且跨界无反向前驱，左右独立校验本地约束及绝对排名后，补一条桥弧，再加交叉账单 O(S)P(T)，其中 O(S) 是生成量总和，P(T) 是输入单价总和。预存集合和后单次数字合成 O(1)。以集合哈希分桶、严格比对键时，配对次数 Σ_S f(S)b(V∖S)，另计散列和集合验证。两边单独保留的标签可能指数多，也可能因限宽而完全找不到互补集合。旧 archive_corridor 已复用相同集合，若继续研究，应让两边在建图时共享可达集合，而非只拼接两个完成解。

### 优先级

候选冲突能直接排除多少旧松弛的优质弧，应在开发集单列统计。首先检验第 1 节的多次过割和第 2 节的联合片段条件。其次只在发现实际不相容后再做第 3 节的细化。若约化量、互斥命中均低，避免耗时引入另一个全局指派求解。所有加强界都需要单独检验能否转化为真实得分。

## 5　转向顺序恢复，2026-12-20 17:09 UTC

以[指定中文原句“如何最快解决受限货郎担问题”](https://www.bing.com/search?q=如何最快解决受限货郎担问题)检索。Bing 返回的前几项与题意不符，百度返回验证页，Google 请求遇到频控。继续把检索收窄到受限旅行商、顺序排序与精确搜索、seriation、permutation synchronization，再以 Crossref 和论文原文核对。未找到能保证本题普遍最快的算法。改问一个可验证的问题，知道相对位置偏差或邻接概率后，能否同时恢复所有任务的位置。

[Singer，Angular Synchronization by Eigenvectors and Semidefinite Programming](https://arxiv.org/pdf/0905.3174)，式 (1.6)–(1.7)、第 2 节，[期刊 DOI](https://doi.org/10.1016/j.acha.2010.02.001)。边测量提供两个相位的差，构造包含方向的 Hermitian 矩阵，主特征向量给出相位；SDP 可放松单位模约束。真实无噪声、图连通且相位一致时，选定参考点就能由任意生成树恢复其余角度。Astra 的真实相邻边位移等于一步，把虚点作为固定参考。低残差指派提供多条互相矛盾的候选弧，错误并非原文的独立均匀离群噪声，所以只能把角度作为位置偏好来试验。原型采用锚定的复数迭代，每次 O(E+n)，另需稠密位置指派 O(n³)。关键困难是不同弧会同时争用同一位置，低频相近并不意味着精确相邻。

[Fogel、Jenatton、Bach、d’Aspremont，Convex Relaxations for Permutation Problems](https://arxiv.org/pdf/1306.4805)，定义 2.1、命题 2.11–2.12 及第 3 节。对可排序成 Robinson 形式并满足相应分解条件的相似度，排序与 2-SUM 二次指派联系起来。无噪声和适当谱条件下可按 Fiedler 向量恢复排序；有噪声时用双随机矩阵和已知偏序约束形成凸放松。Astra 的偏序可限制位置矩阵的各行，位置窗则删除矩阵项。对称相似度会丢掉任务方向，故只借用由相似度预测位置再投影成排列的方法。稠密谱分解一般 O(n³)，迭代乘法每步 O(n²)，显式双随机矩阵 O(n²) 存储。实验的位移投影选择直接解线性指派，完整凸二次规划没有纳入时限。

独立开发记录见 gsd/phase.cpp、gsd/phase.csv。该方法只借用相位估计与排序的结构，未引用文献中的算法性能为本题保证。

## 6　从环状增长转向全序重组，2026-12-20 17:24 UTC

再次用 [如何最快解决受限货郎担问题](https://duckduckgo.com/html/?q=如何最快解决受限货郎担问题) 检索，DuckDuckGo 这次返回分支限界和压缩状态等通用中文资料，Bing 多条无关，Google 仍受频控。按“受约束旅行商→大规模邻域→循环交换与动态规划→树上顺序恢复”继续查 Crossref 与论文原文。要刻画的是可达排列集合、实际可行性检查和账单耦合，不采用外部实现。

[Pesch 与 Glover，TSP Ejection Chains](https://leeds-faculty.colorado.edu/glover/275%20-%20TSP%20Ejection%20Chains.pdf)，第 2.2–3 节、图 1。用一条链和一个环的参考结构保留两个回填成旅行商环的机会，允许连续变动交替路径。若每步扫描所有接入点，链长 L 的一次试探按每点 O(1) 估改计为 O(nL)，枚举所有链仍指数。文中的无向图结构能随时还原两个旅行商环，但不能保证有向费用、线性位置窗和前驱同时满足。Astra 的对应做法是保留合法父路，将候选子段嵌回同一占位区间，在每一步验证起秩和外侧两弧。旧版已经尝试过后继交换，故此处不复做单链重接。

[Ergun 与 Orlin，A dynamic programming methodology in very large scale neighborhood search applied to the traveling salesman problem](https://doi.org/10.1016/j.disopt.2005.10.002)，[工作论文摘要](https://doi.org/10.2139/ssrn.489784)。本次取到 Crossref 工作论文摘要，未以全文细节佐证复杂度。摘要将递归定义邻域与限制标准 TSP 动态规划的状态集合分开，分别覆盖 pyramidal、twisted sequences、dynasearch 及 Balas–Simonetti 等构造。在 Astra 中前者给出子树合并，后者允许按费用敏感度选保留哪些理想。若保留 K 个理想，每个可有 d 个末点、d 个扩展，固定线性标量可按 O(Kd²) 做转移，不包含建图。真实预算和非线性前沿需要额外标签，最坏可指数。

[Bar-Joseph、Gifford 与 Jaakkola，Fast Optimal Leaf Ordering for Hierarchical Clustering](https://people.csail.mit.edu/tommi/papers/ZivGifJaa-ismb01.pdf)，图 2、Algorithm complexity，[DOI](https://doi.org/10.1093/bioinformatics/17.suppl_1.s22)。对固定二叉层次树的 2^(n−1) 种一致叶序，以左右端点为条件递推合并，论文算法 O(n⁴) 时间、O(n²) 空间。这里把固定树改成可选分裂点的区间族，同步维护端点、可平移起始秩、真实账单与两个弧属性。父次序给出跨块前驱的单向检查。此推广的标签数无多项式保证，截断版只作可行解构造。具体实现见 rotation/chart.hpp。

[Pacheco 等，Exponential-Size Neighborhoods for the Pickup-and-Delivery Traveling Salesman Problem](https://arxiv.org/pdf/2107.05189)，第 3 节的 2k-Opt 与 Balas-Simonetti 两节。前者用正反子序列递推一次选择多层嵌套的 2-opt，在文中模型上用 O(n²) 时间和空间。后者以当前位置、末点、提前及延迟集合做 DAG 最短路，文中用 O(k²·2^(k−2)·n) 时间、O(k·2^(k−2)·n) 空间。取送约束可用已访集合判定。Astra 还要验证每个任务全部前驱、位置和累计账单。反转时每条内部弧都可能变化，不能套用仅依赖边界的对称代价差分。适合改用任意有向子段合并，或按加权逆序机会成本生成可换序关系。统一序距限 k 会不公平地限制低费用任务。

## 7　从旅行商转到有序调度，2026-12-20 17:39 UTC

第三次按[如何最快解决受限货郎担问题](https://duckduckgo.com/html/?q=如何最快解决受限货郎担问题)查询，再以带顺序费用的受约束旅行商、单机有前驱的加权完工时间、Smith 与 Sidney 分解逐层收窄。检索到的经典结果支持用串并联顺序恢复纯账单最优。这里把任务产出当作处理时间、输入单价当作权重，原账单相对加权完工时间只差一个与排序无关的常数。

[Lawler、Queyranne、Schulz、Shmoys，《Elements of Scheduling》第 4 章原文](https://www.elementsofscheduling.nl/PDF/Ch04.pdf)，第 4.1、4.3、4.7 节，定理 4.11。满足序列偏好条件且已知串并联分解树时，并联节点归并子串集合，串联节点将相互冲突的最右与最左串合并，以支持合并的优先队列达到 O(n log n) 次比较及同阶附加工作。对纯账单可以直接使用序列的总产出比总单价。加入位置窗或非线性相邻收益后，优先级不再只依赖这两个总和。Astra 的迁移是保留原 DAG 中一个不相交链覆盖，收缩被强制的连续段，得到可解的串并联账单松弛。对每条边从头调用会多出 log n，预存链前后缀的块表后可将全部边压到 O(n³)。见 rotation/profile.md。

[Sidney，Decomposition Algorithms for Single-Machine Sequencing with Precedence Relations and Deferral Costs](https://doi.org/10.1287/opre.23.2.283)，1975，Crossref 原摘要及上述教材第 4.7 节。一般优先图可按具有最大单位耗时权重的初始集分解，存在遵照分解的最优顺序。并不保证每层块都足够小，单一不可分块仍可能是整个 NP 困难实例。已知阈值时可用最大闭包到最小割的变换来决定是否存在超过阈值的初始集，一次需一个 O(n) 点、O(n+m) 弧的最小割，另计分数搜索和块内求解。Astra 的零产出需要处理零分母，整数账单比较更适合产出除以严格正单价的反比写法。不能把纯账单分解固定为真实最优整条路线，适合生成账单下界或起始方案。
