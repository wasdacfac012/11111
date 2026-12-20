# 对称前后 Bellman regret + rank 同步（V12最终诊断）

Agent3 的 chain_regret_sym.hpp 在后向 regret 之外计算同一投影格上的前向最短路 slack。每个真实投影路径的前向、后向 slack 之和分别等于其相对最小费用的超额，因此对称任务 regret 满足 Σρ_sym=2(C−C_chain)，每个相邻弧将两端 rho 均计一次，故虚点闭合物理弧和为4(C−C_chain)。必须将弧费分母从原向后 regret 的2B换为**4B**，不能把两种单位混用。Prefix::next仍是原始账单单位，不需改动。

独立源码复制，不修改冻结A/B或已跑 suffix ChainRank：

- chain_sym_rank_joint.hpp：同 rank hull mode/双指派价格实现，将 SymmetricRegretArcModel 移动为基类值，costHalf使用4B，避免无虚析构的基类unique_ptr直接持有派生对象。
- AstraSymChainRankPrimal.cpp：独立构造，k≤32或者n≤220启用（中小singleton机制试验），mode0主构造，mode2半程progress重建。
- AstraSymChainRank_check.cpp：随机price、μ=1/14、全部合法前缀重建核验，同时验证对称 regret 的双倍精确账单恒等式。
- AstraSymChainRankBound.cpp：固定同一合法开发 witness/H/μ 的根界对照。AstraSuffixRankBoundWide.cpp 将已有 suffix 诊断允许中小singleton，不改原已记录的版本。

编译：

```bash
g++ -O3 -std=c++17 -march=native phase12/AstraSymChainRankPrimal.cpp -o sym_chain_rank_primal
g++ -O3 -std=c++17 phase12/AstraSymChainRank_check.cpp -o sym_chain_rank_check
g++ -O3 -std=c++17 -march=native phase12/AstraSymChainRankBound.cpp -o sym_chain_rank_bound
./sym_chain_rank_primal auto 4.12 15076213 0 < instance.in
./sym_chain_rank_check 14000000 517 1 < small.in
```

## 安全性

在同一112小实例、2预算乘子和随机rank价，**对称+rank+每合法前缀重建**共224runs、1,479,424全排列、234,354可行排列、3,917,774前缀/终点整数阈值及账单检查，零失败。检查 Σρ_sym 恰等于2(C−C_chain)，再验证同一实际非线性目标的向外线性界。记录 sym_chain_rank_checks/conditional.csv；不将其计为224个独立输入。

## 开发诊断（不用于正式盲测挑参数）

8道开发题，包括5道多链/较少链与3道中小singleton全窗(n70/109/195)。所有根界均使用同一高分baseline witness作为固定H和固定μ选择、同CPU1串行、内训练时钟2.4秒、地址空间256MiB。8个对称rank根界均强于对应suffix rank：

| 根模型 | 平均 UB−witness |
|---|---:|
| suffix ChainRank | 3.663851 |
| symmetric ChainRank | 3.382494 |
| 旧 mass-only | 3.631634 |

相对 suffix平均收紧0.281358，相对mass平均收紧0.249141；但3个singleton对称rank均弱于旧mass，不能宣称全局模型支配。代表链题：
- D1-03：38.870940→38.602806
- D1-13：29.672131→29.383832
- DS-06：36.120564→36.004302（原mass39.774964）

全部24个根比较正常，实际最长2.6673s（D1-03 soft拟合之后全验、pure对照额外时间）；逐题 sym_chain_rank_bounds.csv。

实际 primal 使用同CPU0、外部4.3秒、内参4.12秒(cap4.04)、种子15076213、256MiB地址空间，从题面生成（无 witness文件），全部8/8合法、ret0、零超时；合计285.645135 vs mixed baseline303.659244，净−18.014109。共同5道多链相对suffix primal合计+0.286788，仍明显低于高质量基线。开发表 sym_chain_rank_dev/results.csv，不做盲测追加。本结果再度证明更紧根界不能直接变成更高可行分。

## Singleton 全窗精确秩费用：新复杂度方向（尚未实现）

这里讨论结构分支：所有任务无前驱、全窗，因此每条链仅1项。设 d_ij=o_i p_j−o_j p_i、A_i=Σ_{b≠i}max(0,d_ib)。一对 singleton 的对称 regret 恰等于其实际方向账单相对 pair-min 的超额（见 forward/suffix slack 定义）。若物理相邻 i→j 固定在位置 t,t+1，任何第三任务 b 只能在这两项同时之前或之后。

b在之后的费用：
f_b(0)=max(0,d_ib)+max(0,d_jb)。
b在之前的费用：
f_b(1)=max(0,−d_ib)+max(0,−d_jb)。

因此差值 Δ_b=f_b(1)−f_b(0)=o_b(p_i+p_j)−(o_i+o_j)p_b。i/j 的固定直接方向对称 regret 为2max(0,d_ij)。合并两项 A_i+A_j 时，原直接 pair 项被扣减 |d_ij| 后再加 2max(0,d_ij)，净是 d_ij。

### 定理

对任意准确实际秩 t∈[0,n−2]，相邻弧的第三任务 rank-resource 精确 minimization（无额外约束）：

E_sym_ij(t)=A_i+A_j+d_ij+Σ_{t smallest,b≠i,j}[ (p_i+p_j)o_b − (o_i+o_j)p_b ]。

证明：t个第三任务必须在 i,j 之前；其它 n−2−t 个在之后。固定 t 时每个 b 的两种选择独立，选取 t 个最小 Δ_b 恰使总代价最小。每变量仅 v∈{0,1}，下凸包段长1，连续资源分配在整 t 上可取整解。因此这里**秩费用下凸包等于该离散rank子问题的精确最值**；仍然不等于原 Hamiltonian排列最优。

该函数是离散凸，最小值处 t 为负Δ数量（零斜率可任意选）。在弧 rank mode 区间 [l,h] 内取 t=clamp(负Δ数量,l,h)。

### 全弧线排列扫

逐弧重新排序 Δ_b 成本 O(n³log n)，对于 n500 昂贵。可用 rank-one 结构计算所有弧模式：

1. 定义每个任务一条直线 ℓ_b(r)=o_b−r p_b。弧 i→j 的比例 r_ij=(o_i+o_j)/(p_i+p_j)，其 Δ_b=(p_i+p_j)ℓ_b(r_ij)。因此同一 r 的排序与弧端点无关（仅排除端点）。
2. n 条直线两两最多一次交点，正 r 交点总数 O(n²)。将交点和全部弧查询 r_ij 都用**整数分数**排序，比较时交叉乘法，避免浮点近平行误判。r=0 初始按 o 升序，o相同按 p 降序（取右极限）；平行不交。
3. 从小 r 扫到大 r，维护所有线按 ℓ 值排序。普通相交事件交换两条相邻线；同一精确 r 的多线共点用交点图连通分量成组（相同交值），按位置槽位更新组内按 p 降序的右极限顺序。不同交值组不混。若恰在交点查询，左/右任一 ties 顺序都给相同的 Δ 值，故 prefix 相同总线值。相同 o,p 的重合线可任意固定次序。
4. 对当前有序任务数组维护两个 Fenwick 前缀和：Σo_b、Σp_b。为取得 t 个最小且排除 i,j，先取前 t 个，若含被排除端点则增加 prefix长度直到有 t 个未排除项；最多增加2。取两个前缀和减去包含的端点，然后计算 p_total·Σo−o_total·Σp，得到精确最小 t 项 Δ和。每查询 O(log n)。
5. 负Δ数量可以按当前有序 ℓ 的符号二分（或预排序 Smith ratios），再排除 i,j；每实际 rank bin 的最小 t 用凸 clamp。虚点首/末弧费用直接由相应任务方向超额求和。

事件、查询排序 O(n²log n)，全部交换组更新 O(n²log n)（每线对最多一次相交，组内更新总任务数由 pair事件数线性控制），n²条弧每 K 个 mode 查询 O(log n)，总复杂度 **O(n² K log n)**、空间 O(n²)含事件和弧查询。相比泛型逐弧 hull 的 O(n³log n)，当桶数K固定/显著小于n时有数量级意义。它适用于一类真实结构而不是已知样例索引；对一般前驱/窗受限 singleton，某个第三任务可被强制在前/后，需额外处理 arc-dependent allowed set，不能直接外推。对非singleton链仍使用通用凸 envelope。

本公式与扫算法只做数学推导，尚未编译或独立实验；未来优先把它用于 n500全窗的更快rank矩阵构造，再测是否比旧 mass 上界与实际搜索更有潜力。当前中小singleton数据即使对称rank也没有超过旧mass，故不能保证加速计算必转化为实际分数。

