# V14 宽链 last-divergence 的增量双指派证书（开发原型）

延续 `group_review_last.md` 的最后分歧类证明。本阶段在CPU3新增 `group_last_ap.cpp`（独立C++17静态核）、`group_last_root.cpp`（复用原全局RankJoint价格，导出严格真实目标切线阈值及类固定模式）、`group_last_ap_check.cpp`（独立小规模穷举）、`group_last_realcheck.py`（历史小题真实模型精确分数切线审计）。不修改任何冻结求解器/原908，不访问新正式盲集，不输出参赛路线。

## 1. 宽链最后分歧与嵌套匹配

固定合法基准 w；任意不同真排列 P 的最后分歧位置 t（1-based）后缀必与 w[t..n) 完全相同，且 P[:t] 的集合恰是 S_t={w[0],..,w[t−1]}。前缀末任务 i≠w[t−1]，i∈S_t。故按(t,i)分成互斥且覆盖所有不同真排列的类，无论链宽及拓扑结构如何。

在固定根双AP价格下，记最大弧权 A、最大槽权 D，原根值 U0=optA+optD。对其原最优对偶u,v取非负约化损失 RA,RD；任意真实完整排列的静态权和等于 U0−ΣRA−ΣRD。原模型真实模式权可能比A,D的逐格最大值小，额外slack均非负。使用损失最小化表，求下列两张前缀匹配：

- 弧行：[虚起点 d, w[0],...,w[t−1]]；列：[w[0],...,w[t−1],w[t]]（当t=n，末列为虚终点d）；禁止格维持原根禁边。真实P前缀连同桥至固定后缀首项必产生一个该方阵的完美匹配。末列必须由真实末任务i匹配，不能由虚起点匹配，也不能为w[t−1]。
- 槽行：S_t；列：0..t−1；真实P的已访问集合形成完美匹配。位置和部分前驱已在原矩阵允许域中；该匹配仍放松剩余顺序约束。

**嵌套性质：** 从t到t+1，原弧尾列w[t]自动变为普通已访问任务列；新增行w[t]、新增尾列w[t+1]。不需移除、重排、恢复任何历史权重。槽方阵也增加一个任务行和相应新rank列。这允许以原匹配和原对偶继承、追加一个row/col的方式，用一次增广求下一前缀最优匹配，而不是为每个t从零Hungarian。

### 增边精确性证明

设已有min AP的双对偶满足u_i+v_j≤c_ij，匹配格紧；新增列j*，置v_j*=min_i(c_i,j*−u_i)，然后新增行i*，置u_i*=min_j(c_i*,j−v_j)。若原行到新列全禁，任取v_j*=0不影响旧行可行。只就允许格取min。新对偶整体可行，旧匹配仍紧。对新增未匹配行进行常规Hungarian一次最短交替增广，直到唯一新列被匹配；更新的对偶仍可行且全匹配紧，因强对偶即新AP全局最优。真实基准路径提供每t无条件AP的匹配，故正常数据不遇整体无匹配。实现每个grow O(t²)，所有t累计O(n³)，空间O(n²)。

## 2. 一次Dijkstra求全部末端的真AP机会代价

对当前弧min AP匹配 M、末列 b，设 r=M^{-1}(b)。在行图中 x→y 的非负边权为 c_x,M(y)−u_x−v_M(y)，禁止格无边。以r为根做一次最短路，得到所有行的dist(r,i)。若强制 i→b，任一实现需改变当前匹配中的一个包含该边的交替环（其他环的约化损失非负）。沿 r→...→i 的路径再以 i→r 闭合，构成最小环；其代价为 dist(r,i)+c_i,b−u_i−v_b，取最短简单路径即可，故

```
forcedArc(t,i) = APmin(t) + dist(r,i) + c_i,b − u_i − v_b.
```

i=r时公式自然为0额外损失；若强制格不存在或不可达则INF。计算全部i只需一次dense Dijkstra O(t²)，各t总O(n³)。直接忽略不可取虚起点和当前基准端点。不再需要每类重求AP。既有 `avoid` 辅助函数保留作额外敏感度接口；正式核采用 `forceColumn`。这一步是精确AP强制机会代价，而整个真实原问题仍NP困难且未精确求解。

## 3. 固定后缀的真实mode结算、桥弧类条件与严格cutoff

对t后固定后缀任务的槽位，其真实rank明确，同时前t任务的累计生成量固定（由集合S_t，不论排列）；故每个后缀任务的原模型mass/rank模式确定。使用原 `RankJointModel::slotActual` 和 `arcActual` 计算真实模式权。对固定槽/弧，再加“根格最大值−对应真实模式权”的非负slack，确保固定后缀不继续占用错误rank/mass的乐观最大值。将固定后缀弧（包括尾到虚终点）的损失和槽损失累为 `suffix[t]`，外加上述真实模式slack `extraSuffix[t]`，严格不包含桥入后缀的弧。

类(t,i)的桥弧i→w[t]（或虚终点）的离散rank=t−1，质量累计=Σ_{j∈S_t}O_j−O_i，亦可查原固定价格下的真实弧mode。额外桥slack `bridge[t,i]=A_i,w[t]−arcActual(...)≥0`。若某候选查不到模式或无法验证额外值非负，代码保守令额外slack=0，退化到原最大格上界；**不能据未经证明的缺失mode误删候选**。对真实基准后缀任何模式验证失败则取消整个导出，不输出证书。

于是每个t类的下界为：

```
L_t = slotAPmin(t) + suffix[t] + extraSuffix[t]
      + min_{i∈S_t, i≠w[t−1]} { forcedArc(t,i) + bridge[t,i] }.
```

原模型真实线性化切线值不超过 U0 + constant − L_t。前缀桥弧在forcedArc出现一次、桥slack另加一次；suffix从后一任务自身出弧起算，不重复桥。从基准H=Q+G(w)>0出发，若真实P严格提高分数，则其准确切线标量

```
s1(P) = T*[G(P)/H − R(P)/500000 − C(P)/B]
      > s1(w)
```

（ln(x)≤x−1）。原固定模型已经用合法预算乘子对上式构造整数上界，故若

```
L_t >= cutoff = U0 + constant −
                 [ floor(T*Gw/H) − (T/500000)*Rw − ceil(T*Cw/B) ],
```

该t内不可能有更优真排列。注意方括号用向外整数舍入确保不大于准确s1(w)；不能用“基准自身静态root损失”代替真实切线cutoff。`group_last_root.cpp`导出此精确整数阈值，额外模式及前缀/后缀损失均64位；旧V13二进制没有constant/cutoff和实际模式，若不给外部合法阈值，只能得到静态损失诊断，绝不能声称真实得分裁剪。对原根模型切点H=0则主动拒绝（如DS-11，全质量收益0，无对数切线）。

本核固定所有原Joint价格；因此没有针对t重训练或按测试调整乘子。根模型的具体clock预算会让重新训练的矩阵与历史V13保存矩阵略有差异，不能将两者变化归因于条件证书。每次独立导出一个根之后，该根内所有位置使用同一矩阵同一对偶同一阈值。

## 4. 小规模验证、开发结果与计算成本

独立人工矩阵600例n=2..7，穷举每步AP及强制尾列的最优值：6019200次匹配排列、8300个强制尾列条件、32743条合法静态distinct路线、2700个最后分歧类；全部条件AP值逐整数一致，真实路径静态损失均≥类下界，零失败。`group_last_ap_check.log`。

真实模型另在既有小规模精确集前30题上（已有optimum witness，非新盲）调用真实RankJoint导出，每个预算可行且非witness真实排列均以 Python Fraction 检查 `U0+constant−L_t >= T*(G/H−R/500000−C/B)`，不依赖浮点得分比较。共31497条非witness预算可行真排列、134个严格切线可裁类（104个t>1），30根导出成功，零违反。`group_last_realcheck.log`。这说明原始切线和suffix mode结算的实际联合实现不是仅人工矩阵上的证明。该历史验证的种子为已知最优，不宣称构造或实得分改善。

两个大开发例（原合法witness）：

|题|N|root top|integer cutoff|原UB|合法witness|实际切线可裁t类|last kernel时间/s|root导出/s|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|DS-06|480|5040222273|9120626207|43.0480147606|17.292164753171|1|0.353875|2.152879|
|D1-01|453|6966601248|9281169782|54.2210701178|21.433446066533|1|0.219832|2.893799|

两个可裁t类均只是显然不可能的t=1，**没有取得大规模实际非平凡裁剪突破**。真实后缀slack虽然分别累计2.013e9、0.942e9整数权重，并且L_t大于基准粗静态loss的t数量已达105/59，但基准粗静态损失不是实际得分竞争所需的cutoff，所以不得把这两个数字称作真正可裁类。

失败原因：根全局模型松弛差距巨大（UB远高于合法基准）；一旦未知前缀扩大，固定后缀虽能精确结算，前缀双AP仍允许许多相邻弧、质量与位置互相矛盾的模式。条件前缀模型没有利用“整个S_t已知”带来的预算极值或任务内部前驱限制强化。两例的class核时间较小而根训练耗时大；系统4.3秒预算不能不计根+种子+真实构造开销。未建议当前独立原型取代成熟算法。

复杂度：完整last核 O(n³)时间（n个插入、n个dense Dijkstra，各O(t²)；另O(n²)导出桥权），O(n²)空间保存矩阵和增量状态；若真实模式查询内部为O(1)（现有 `arcActual/slotActual`），不会增加阶数。根Joint训练是额外阶段不包含在此复杂度/计时。类界是静态松弛，不是原问题多项式精确算法。输出所有n个t界仅O(n)，如果需要全部(t,i)界，可以O(n²)保存敏感度而不改变总体阶数。

## 5. 下一阶段：精确条件预算极值的 O(n²) 聚合，非纯调价（理论，尚未实现）

原始真实账单 C=F + Σ_{a before b} o_a p_b（o为生成量、p为输入收费）。给定t，固定S_t、固定后缀：前缀与后缀的交费为 O(S_t)·P(complement)，后缀内部交费C_suffix精确，故只有前缀内部账单可变。对前缀S，令

```
Mmin(S)=Σ_{unordered a,b∈S} min(o_a p_b,o_b p_a)
Mmax(S)=Σ_{unordered a,b∈S} max(o_a p_b,o_b p_a).
```

两式分别是真实无前驱/窗口限制的精确最小和最大内部账单：按比率o/p升序或降序即可同时实现全部pair取min或max（p>0，比率比较用整数交叉乘法）。在一般有约束时是有效的下/上界，不必能同时达到；精确预算极值仅限放松前缀集合模型，不能冒称原约束极值。

强制前缀末项i，则所有S\i任务在i前，内部最小/最大值变为

```
MinEnd(S,i) = Mmin(S) − Σ_{j∈S\i} min(o_i p_j,o_j p_i) + (O(S)−o_i)*p_i
MaxEnd(S,i) = Mmax(S) − Σ_{j∈S\i} max(o_i p_j,o_j p_i) + (O(S)−o_i)*p_i.
Cmin(t,i) = F+O(S_t)P(complement)+C_suffix+MinEnd(S_t,i)
Cmax(t,i) = F+O(S_t)P(complement)+C_suffix+MaxEnd(S_t,i).
```

从空前缀按 w 顺序加入新任务，只需O(t)更新 pair min/max 全局和及每个已有任务的incident pair和；每(t,i)条件极值O(1)读取。全t、全末点 O(n²)时间、O(n)额外空间（若保存全表O(n²)），与强制末列机会损失矩阵天然等阶或更快。保留64位账单、128位乘除，范围和原评分器一致。

**严格强化方式 A：类预算必要性+预算乘子credit收缩。** 若Cmin(t,i)>B，整类无任何真可行路径，安全跳过此i。原Joint模型用了mu≥M的Lagrange预算乘子，且类内所有真路径的C≤B' = min(B,Cmax(t,i))。原本预算松弛常数含 (T/M)*(mu−M)，是用全局C≤B代替额外预算项的credit；在此类可改成 (T/M)*(mu−M)*B'/B。无需改变已有A,D或价格。为保持整数安全，可在对应端点的loss补上

```
floor((T/M)*(mu−M)*(B−B')/B)
```

再与该i强制弧机会代价一起取min。仅适用于原模型budget constant确实按上述定义构造，且mu≥M；如果模型mu=M，没有credit强化，但仍有Cmin预算排除。当每类已知前缀可最大账单小于硬预算时，原根大预算乘子造成的松弛可能明显被削减（尤其早期t）。**不得用Cmin替代B'收紧credit**，下界不能作为所有可行路径账单的上界。

**严格强化方式 B：完全独立的真实G−R弧AP与条件最低账单切线。** 另建整数弧值 W_ij=500000*g_ij−H*r_ij（无需rank/mass近似），用同一个last嵌套增量AP和强制尾列Dijkstra。对(t,i)得真实前缀和桥的G−R上界Wprefix，固定后缀内部Wsuffix确切。对任一真合法P：

```
500000*H*B*[G/H−R/500000−C/B]
  <= B*(Wprefix + Wsuffix) − 500000*H*Cmin(t,i).
```

只需与基准同一128位整数值比较，若不大于基准则整个(t,i)类不能改进。真实预算最低账单与收益上界并非同时可达，无须声称存在达到组合界的路线。该核可作为与固定Joint条件界取较强者的独立证书，利用精确条件费用极值，摆脱根价格很松的限制。仍是松弛的O(n³)时间/O(n²)空间。

若两者仍很弱，可进一步用固定前缀集合诱导的链对账单DP，把前缀min/max从自由比率序加强为保留多链/窗口的费用界；但全t重算可能O(n⁴)，应研究沿w的新增任务增量更新两链些局部DP。更值得做的不是再次调整根训练权重，而是对每一未裁(t,i)类用以上独立费用证书加真实目标AP；选极少数接近可优化界的类做实际前缀精确预算Pareto或大块双指派搜索。所有未成功证明的类保留启发式意义，不将有限候选搜索误称为全局精确。

## 6. 复现与文件

```
g++ -O3 -march=native -std=c++17 phase14/group_last_ap.cpp -o phase14/bin/group_last_ap
g++ -O3 -march=native -std=c++17 phase14/group_last_root.cpp -o phase14/bin/group_last_root
g++ -O3 -march=native -std=c++17 phase14/group_last_ap_check.cpp -o phase14/bin/group_last_ap_check
taskset -c 3 phase14/bin/group_last_ap_check
taskset -c 3 python phase14/group_last_realcheck.py
taskset -c 3 phase14/bin/group_last_root phase12/dev/witnesses/DS-06.out phase14/groups_dev/DS-06.last.bin < phase12/dev/inputs/DS-06.in
taskset -c 3 phase14/bin/group_last_ap phase14/groups_dev/DS-06.last.bin
```

二进制含n、RA/RD、0-based基准排列、精确root cutoff、固定后缀额外损失、桥额外损失；旧 `groups_dev/*.bin` 无后三项，原型兼容旧格式但仅比较粗静态损失。实际逐类数据 `DS-06.group_last_actual.csv`、`D1-01.group_last_actual.csv`；历史原静态矩阵试验 `*.group_last.csv` 是较早版本，仅供失败记录（旧核直接avoid末列基准，未排除虚起dummy）。`group_last_dev.log`保留完全运行轨迹；第三个DS-11因H=0按预期不导出，前两题导出和核运行正常。没有正式盲试和真实提分数据。本阶段完结为严格通用证书核及预算极值迁移建议，而非成绩突破。
