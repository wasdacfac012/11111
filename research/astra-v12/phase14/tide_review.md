# AstraTide 单进程版静态交叉审计

审计对象：AstraTide.cpp（共2795行，重点 astra_chain::SparseResource、price_stage/threshold/visit、warm_single::take/sparse_pass/mature/rolling/solve 及旧V10 typed copy）。审计期不运行求解程序、不占测试CPU；此为静态数学/代码审查，正式性能必须以独立已有实测为准。未修改候选。

## 1. 稀疏图与预算投影：通过

- astra_chain::cover() 仅在 solve 初始、原约束上执行一次，以原前驱闭包求最小链覆盖；Tide没有Consensus之类额外顺序约束，完整图为**原问题**进度图。固定链进度 q 决定唯一真实已访集合、累计生成量和绝对位置。
- build 从root按BFS发现q，仅在 ready(q,t,a)满足原窗和全前驱req时增加边；ProgressHash仅普通状态查找，数组元组全等解碰撞，不是输入指纹。层次严格递增，编号拓扑有序；mp沿边更新，完整发现后是原图精确最小前缀费。反向cmin/cmax及真实G/R独立界恢复正确。
- 预算边删减用 C0+mp(source)+edgeCost+cmin(dest)>B。必要性是原路径各段下界；充分性是最小费前缀/这条边/最小费后缀可在相同q拼接，且末项只影响目标没有额外硬约束。删边后重算 cmin/cmax、安全 lastMask；任意保留状态至少有一个可延续到终点的路径（除终点）。
- build返回的graph布尔值为函数返回值，不直接采用成员built（后者可能在后续totalStates cap之前置true）；当180k节点、600k末状态或时间cap导致return false时，不使用部分图发证。对于完整但不可行图，graph可为true而feasible=false；外层要求二者同时成立才发证。不会把部分/不可行图误判为全局最优可行路线。

## 2. price_stage 的严格证书：通过（有工程边界）

令 H>0，真实变量费用c、累计G/R分别以原整数单位计算，
    W_H(G,R,c) = (500000G−HR)B−500000Hc.
它是真实标量 G/H−R/500000−c/B 的正比例整数（尺度H·500000·B）。price 在完整预算投影图上对每个(q,last)计算精确整数最大后缀 W_H。价格H取多少、搜到何种支持解不影响严格性；超预算完整标量路径只用于学习H，offer仍验证原预算。

若 incumbent X*=Q+G*, 设 s=X*+H, δ=X*−H，则
    log(X*/H) >= 2δ/s                 (δ≥0)
    log(X*/H) >= 2δs/(s²−δ²)         (δ<0).
前者来自正atanh幂级数，后者来自负实数下的几何级数尾上界；X*=0时用极负阈值放弃此剪枝。threshold 用这两个真下界乘整数尺度并向下取整，再加准确的费用/风险/常量修正，得到 incumbent 标量阈值。对所有真补全 X>0，log(X/H)≤(X−H)/H，所以任一前缀/后缀标量上界不超过该阈值时，补全不可能严格好于相应合法 incumbent。给定题面N、B、G/R/收费界，公式的128位整数中间量受控，den为正；不存在拿大浮点数作严格剪枝。浮点仅用于bank排序、实际候选值的区间内部择取，后者由otherHi处理不确定性。

visit 在完整图上对所有未被安全费用/标量界排除的后继递归；f排序仅改变访问顺序。每个子递归超时false向上传播，complete需整棵递归覆盖且bank非空。中途price建表超时仅返回−1，没有将部分plane加入bank；已有bank仍完整有效。每张plane用完整路径回溯再次验证整数W等式。bank单表内存门限600k×16B，32MiB保留至少一张，所以bank[0]不会在有效price后因limit=0而越界。未见把精确线性支持路线直接当作原非线性最优的问题；真正证明来自完整覆盖或严谨阈值排除。

若offer换了真实候选但bestLo因区间舍入没改变，visit只在bestLo变化时refresh阈值可能保留旧阈值。不过旧合法incumbent仍是合法下界，且若真实旧候选可能高于最终候选，otherHi保存其上端并阻止最终证书。complete && have && otherHi<=bestLo 因而保守安全；仍不能保证发证的充分性（过于保守数值重叠可不发证）。

## 3. 同进程warm重启：通过

两次 sparse_pass 执行相同原约束完整图，不拼接前一次部分搜索的标签。入口设置 stopAt/mode/resourceVariant，重置 interrupted/memory/rootHi/otherHi/live、trace为根哨兵，resourceGraph=SparseResource{} 清理所有旧 q/locate/lastMask/cmin,cmax/cuts/H/计数等图内成员。由同一 cover() 的静态原问题进度表示重建。资源图/trace在每次返回前再次释放，旧局部lab随search返回析构。全局expandedLabels、各种诊断计数有残留，但证明不依赖这些总计数，仅按位周期检测时间；live明确重置。原始 chain best/have/bestSol/区间保留，champion存在时重新 offer 经eval验证。如果 mature的新候选明显更优，正常更新；若区间重叠，offer可保持旧值或保存对应otherHi。

otherHi在重启时清空的安全性依赖于第二次重新完整覆盖**全部原图**，而非沿第一轮残图继续；这是当前实现正确成立的关键。如果未来改为从第一轮删减后的非严格图或前端标签恢复，不能机械清空otherHi。当前第二阶段全部未展开分支必须重新严格排除，旧候选也在其覆盖集合内；若未覆盖完全，interrupted或graph=false阻止发证。若生成的新候选与旧值不确定，最终条件otherHi<=bestLo仍阻止误证。

## 4. 总体证书与最终输出边界

- sparse_pass 只有 graph&&resourceGraph.feasible 后，price_stage完整证或 sparse ResourceSearch 未截断且 have&&otherHi<=bestLo 才令proof=true；price失败回到普通稀疏标签搜索。这些算法都覆盖真实原图，不是受限额外偏序。因此条件满足时可合法称原问题 GLOBAL_OPTIMUM，而不是“线性最优”。
- 在确认证书前还 eval(best)，如果不合法或其区间上端严格低于已有champion下端则取消proof；若证明成立，take(best,true)在区间重叠时也替换为已被完整图证明的路线，合理。正常非proof take只接受新区间下端严格超过旧上端，可保留极近似并列但真实略劣的old champion（保守，不构成违法）。最终stdout的champion只能由原始 exact eval 可行候选得到。
- mature 的旧V10 search/za/YW/浮点评价不直接用于proof，仅生成候选。rolling的标量解也只生成真实合法路线；driver明确不从rolling的状态图、标量DP或价格UB置proof。N=1且Q=0设Q=1等价原评分器的特殊quality=1处理。
- mature只调用一次；typed copy完整传入n,Q,B,C0,flat,freeRun,topo、有效原窗、token/fee、直接前/后继、传递闭包、全部真实弧值及生效缓存yb。dummy行列保持独立命名空间的静态零值，未与稀疏阶段共享可变数组。未运行旧V10 reader，避免二次读stdin；未见跨阶段图数据污染。若未来同一进程重复在不同实例调用mature，必须重置V10全局状态（例如au/aE,zE/al,cache,za），当前一题一次的main没有这个问题。

## 5. 需要保留的风险项（工程而非本轮数学误证）

1. **异常会丢已有合法见证**：top-level main catch直接返回4没有输出。price、稀疏构图、回溯、mature内部任一logic_error/overflow_error/bad_alloc将导致零分，即使champion已合法存在。未来版本可将各阶段包在单独catch、重新eval并输出champion、proof=false；严禁在不完整阶段仍保留精确标志。冻结测试期间不擅改。
2. **时间软限非硬保证**：price的visit每16384调用测时，某次较重的price/threshold/多标签支配扫描可跨截止；resourceGraph.build的边投影、独立极值表和回溯若在最后一次检查后很重，也没有处处测时。mature内部局部预算从typed copy后重置局部时钟，copy在外层rest预算计算之后发生，固定0.08s余量不构成数学保证；rolling回溯/表初始化同理。外部4.3s实测仍是必要条件。
3. **内存软cap叠加**：Tide包含旧bound、稀疏、price和rolling、成熟V10的独立全局静态数组；表/trace/旧分配器页可能跨阶段存活或不立即还给OS。32MiB bank上限在新建plane后执行淘汰，瞬时可多一张plane+pick；240k活标签/1.5m trace等cap不是严格RSS总量。malloc_trim仅GLIBC下调用，效果不保证。应以256MiB外部限制和真实RSS验证，不宣称资源上界已数学证明。
4. **时间分配和warm重建弱点**：sparse变量记录第一次 graph完成与否；第一次因极短预检超时/600k cap而false，后续不尝试长时间重新build，即使mature已经找到很好合法见证。这是可能漏掉提高/发证机会的工程策略，非不合法或不安全证书。
5. **合法构造不保证存在**：若第一次无法找到可行路线，warm可能失败，reserve可能为零，mature也不是一般NP困难可行性问题的完备求解；无champion返回3。正常合法输出的承诺是“返回的排列合法”，不能宣称所有合法输入必有合法输出。
6. **证书的实验边界**：静态审核支持上述严格条件；不能仅凭源代码审查宣布正式CPU时间/内存、所有输入合法、候选提分或精确证覆盖比例。Tide非此前冻结wrapper，正式成绩只能属于其实际冻结binary与独立测试协议；原始908未因本审查改变。

总评：在当前原约束单实例、两次稀疏pass从根完整重建且所有time/memory/error标志如代码所示的前提下，未发现warm重启导致不安全剪枝或GLOBAL_OPTIMUM误标的数学错误。最值得工程加固的是阶段异常仍保留合法champion、时间检查与瞬时内存、预检失败后的重试策略；这些应在新的独立冻结候选中处理。
