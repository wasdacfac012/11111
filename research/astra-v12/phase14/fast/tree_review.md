# tree.cpp / forest.cpp 独立静态审计

范围：当前 phase14/fast/tree.cpp、forest.cpp 与引用的 old/AstraJoint.cpp reader/eval、phase12/pareto_envelope.hpp；不修改原始程序，不运行重测试。结论：完成态的**受限标量最大值**递推成立，未找到会使完成态邻域标量界误证的数学漏洞。但它不能证原问题全局上界，且资源中止字段、将来内嵌重启等有边界。

## 1. 树递推（tree.cpp 51–117）

固定初始合法排列中的成员区间A、B。A在B前时其拼接真实恒等式：

    c(AB)=c(A)+c(B)+sum(o_i:i∈A)*sum(p_j:j∈B)
    g(AB)=g(A)+g(B)+g(last(A),first(B)), risk同理
    W=B_budget*(S G−H R)−S H*(C−C_fixed), S=500000.

跨段费用只取决于成员，并不取决于内部顺序。固定成员、绝对起始位置、首末任务时，最大W可单值支配其他内部路（**仅线性W问题**）。tree::combine 两轮max-plus消去左末p和右首q，O(s²t+st²)，输出首i末j；from[q]、lv[j]保存最佳前驱，不优于此前累积值则保留原完整见证。固定树节点只尝试允许的两个方向；初始合法顺序保证直向没有跨段反向前驱，翻转当且仅当没有原左任务为原右任务的前驱（传闭包preds检查成立）。叶子绝对位置判窗，内部 earliest/latest 是各成员释放和截止给出的必要界，不会误删合法排列。根所有状态和方向遍历完，取得树邻域最大W。只覆盖该树合法层次翻转，不覆盖原问题其他排列。

## 2. 森林递推与稀疏缓存（forest.cpp 19–73, 94–122）

固定原秩连续原子，各原子内部路径不反转，可起位置窗精确等于逐任务窗减去原子内偏移后的交集。区间[i,j)任意摆放的必要起始窗为逐原子 at[h].lo + len(h) − total_len 的最大值及 at[h].hi 的最小值，再限[0,n−total_len]。实际每次递推到叶子精确检查起点，粗界只是早拒。

任一二元括号化的顶层存在某个原序切点h，两个子成员分别为[i,h)、[h,j)，可正常连接或翻转连接。遍历所有h并递归，因此覆盖所有固定原子的 separable permutation，且只覆盖这一类。相同状态和端点的W最优代表可拼接：首末原子对应的实际首末任务唯一，跨段费用同上。forest.cpp:35 的 splitOK[h][j]<i 是右段直接前驱所属最大原子号检查，精确排除左段→右段直接前驱。初始合法拓扑路排除反向边；任何跨两段的传递路径至少有一个直接前驱跨切点（中间原秩必在端点间），故不会漏过传递前驱禁制。原子内部随初始路合法。

缓存键(i,j,s)编码唯一。freeStarts 仅当每个原子允许[0,n−len]任何起点时省略s，此时合法性、W的确与整体平移无关，因此折叠合法。unordered_map rehash 可使迭代器失效，但现有对Cache对象的引用、指针有效；未erase，cand保存指针安全。递归严格缩短成员区间，无同键递归环，ready提前标记不会正常读取半成品。共享val/data0数组在所有子递归收集完后才写入，随后不再递归dp、只追溯arena，而且每个hit清理val[p]=bot，不会跨状态污染。若中止导致共享scratch或ready项部分写入，abortSearch为全局粘滞真，后续递归返回none，且不会发送完整证书。

复杂度：每个(i,j,s)最多 O(M²)首末原子状态，M≤42；一次合并O(M⁴)上限，M个切点，共O(n M⁷)保守最坏时间、O(n M⁴)存储（freeStarts去掉n因子），实际稀疏状态远低于此。不是多项式精确求解原NP难问题。

## 3. 严格界可以怎么使用

当前程序调用原eval验证初始路线及budget。定价H固定后，DP不要求中间或最终标量代表预算合法，因此是结构邻域内、含超预算路线的标量松弛。

记 X=Q+G、分母D=Q+100000(n−1)。由log凹性，任意当前邻域合法排列满足

    score ≤ (100 H / D) exp((Q−H)/H − C_fixed/B_budget + W_max/(H B_budget S)).

初始X>0时H=X_initial，初始非线性目标与切线相切，margin=W_max−W_initial，故

    score ≤ score_initial exp(margin/(H B_budget S)).

**仅 complete_scalar=true 才能依据精确整数margin判断该邻域切线界；若margin=0，证明初始路线在该受限邻域内原非线性最优（松弛还含超预算路）。若margin>0，则不能断言有任何真实改进。** 单一最大W资源代表可能超预算、也可能丢弃同端点的非线性更优路。当前check()仅在候选严格整数 exp_interval 下界超过当前合法上界时接受，且重新核验完整路的bill/gain/risk，故champ合法且不会降低真实分。它不完整枚举非线性邻域。

stdout路线及JSON浮点before/score仅展示，不是严格向外舍入证书；公式需用原始整数margin、H和严格exp区间重算。程序没有输出全局最优性证书，务必维持范围。

N=1,Q=0时程序把Q置1，对应评分器约定0/0质量=1；N≥2若初始X=0，程序用H=1，不能用相切乘法公式（初始score=0），应回到一般切线界。现有 check.py 写H=X_initial而不是max(1,X_initial)，故某些零质量零弧收益例可能错误对照；应调整检查脚本并单列该情形。程序主体仍有正确正H标量定义。本审计不猜测零例实际覆盖。

## 4. 风险与建议

- **截断字段误读**：tree.cpp:138–143 和 forest.cpp:124–128 在 abort 时 scalar_bill 保持0；当前两个check.py 的 top_feasible = scalar_bill<=budget 会把未完成误判为预算合法。margin在未完成时只是部分已发现标量值，甚至bot−initialW，无上界意义。必须先过滤 complete_scalar，未完成scalar_bill/margin标NA。已保存tree/forest小样280/140及开发70/35行均 complete_scalar=1，故此隐患**不影响现有记录**。
- **资源限制非绝对保障**：tree arena上限按节点数，vector扩容可能暂态双倍内存；forest每1024新缓存状态检查资源，Cell存在对齐、容器开销，分配及一大合并可能跨过硬上限或截止。当前程序不捕获bad_alloc，亦不保证4.3秒内总能保留输出。外部硬限时/256MiB和失败计零仍必要；不能把软阈值等同于通过硬限制。
- **重入/融合必须重新初始化**：当前每进程一次实验。若移入正式单进程solver并重复调用，必重置arena、top/topId、abortSearch、initial、champ、H、前缀表、计数器、forest::table/at/offset/freeStarts/各区间上下界及val等。旧价格、成员或ready缓存可能给错误证书。这里只交代集成约束，不修改独立程序。
- 输入初始路径的n个任务经eval核验合法、唯一；其文件尾额外token未拒绝，但实际计算只使用前n个明确的合法排列，不会因此改变独立实验目标或上界。
- **整数容量**：原reader限制n≤500、Q与G合计<1e8，R≤499000、B≤1e15、单任务生成量≤50000及费用≤10000，段内bill≤6.3e13、跨段乘积≤1.25e14。int/long long及signed 128-bit W、bot=-2^124留足范围；coeff>0，forest e.fee/coeff为整除跨账单。未发现溢出令完成态误证。

总判定：当前单次进程、未中止完整标量运行及受限组合空间的明确条件下，递推、稀疏缓存、前驱窗拒绝严格。它是受限邻域标量界与可行改进器，不是全局上界；不能把标量margin改进量视作原目标分数。
