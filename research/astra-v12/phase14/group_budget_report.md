# V14 条件前缀预算极值与 μ 余量 credit：实现与严格验证

本轮把 `group_last_report.md` 第5节的方式A实现为独立整数核。只运行CPU3的小规模人工及历史精确实例，不运行新盲或大规模；未修改旧 `group_last_root.cpp`、`group_last_ap.cpp`、冻结候选及908。不生成真实参赛路线。

## 1. 条件账单极值定理

固定基准合法排列w，最后分歧类(t,i)具有同一已访问集合 S_t、同一完全确定的后缀w[t..]，不同前缀末端i∈S_t且i≠w[t−1]。原账单为

```
C=F+Σ_{a before b} o_a p_b
```

其中F含固定初始输入费和总输出费用；o≥0，p>0。固定后缀中的内部费用CSuf(t)和前后缀交费 O(S_t)*P(complement)完全确定。定义 M_min/max(S)=Σ_{unordered a,b∈S}min/max(o_a p_b,o_b p_a)；由于比率o/p（精确整数交叉乘）升序/降序可同时实现每对任务的min/max，M_min/max为松弛的无几何约束集合最小/最大内部账单真值。

强制末端i时，所有其它前缀任务必须在i前。令 incident_min/max(i,S)=Σ_{j∈S\i}min/max(o_i p_j,o_j p_i)，则所有允许的前缀排列中真实账单有界：

```
C_min/max(t,i)=F+CSuf(t)+O(S_t)P(complement)
             + M_min/max(S_t)−incident_min/max(i,S_t)
             + (O(S_t)−o_i)*p_i.
```

在无前驱和位置窗的固定前缀集合问题中，两式可达（把除i以外的任务按比率升/降排序，最后选i）；有原前驱窗时仍是严格必要账单下/上界，但端点或排序可能不可行，不能称为完整原问题的实际极值。

若 C_min(t,i)>B，则整类不可能有预算可行排列。若 C_max(t,i)<B，则对任何该类真可行P，有其实际最强可知预算上限B'=C_max，而非原B；通用取B'=min(B,C_max)。

## 2. 在固定 Joint 价格下减少预算 credit

固定原双指派价格模型的参数mu≥M。原真实线性切线(s1)的预算项为−T*C/B；模型使用−(T/M)*mu*C/B，并在上界常数增加 k=(T/M)*(mu−M)，由硬预算C≤B保证有效。这一步对每一个真实排列的数学关系是

```
s1(P)=s_mu(P)+k*C(P)/B
     ≤ s_mu(P)+k       [原来]
     ≤ s_mu(P)+k*B'/B [当前类].
```

因此在原类损失下界上增加

```
creditLoss(t,i)=floor(k*(B−B')/B)
```

保守向下取整，有效性由完整真实排列的原模型费项恒等式及预算上限共同保证。只额外扣一次该预算credit，不额外计算成本，不改变任一矩阵格或原拉格朗日价格；必须先检查C_min>B（直接排除端点），绝不能将C_min代替B'。当mu=M或C_max≥B，余量credit为零。

`group_budget_extrema.hpp`: 前向加入每个新任务时更新 min/max 全局 pair 和与所有已见任务的 incident pair 和，累计O(n²)；后缀费和内部交费反向O(n)，每个(t,i)极值O(1)。保存所有端点表 O(n²)空间，若只流式消费可O(n)额外空间。账单和累计交费64位（源输入范围o≤50000,p≤10000,n≤500，pair sum<6.24e13）；计算极值最终加总和credit乘除使用有符号128位，且显式拒绝超出合法B≤1e15, mu≤1e9,T≤1e10范围。全部向下取整而非浮点。传播的类标签仍只是必要上下界，不是原问题多项式精确预算优化。

`group_last_budget_root.cpp`: 由前次新原型独立复制改造，继续复用原 `RankJointModel` 训练一次价格，导出的某(t,i) bridge额外loss含原固定rank/mass真实mode与当前预算credit；若C_min>B，置该末端附加损失为1<<60（与已有 `group_last_ap.cpp` 的INF一致），核取min时忽略该端点。`group_last_ap`原有渐增AP/强制末列及真实整数cutoff均不变，原文件未改写。新导出器接受可选第四个命令行参数，在同一根矩阵、同一价格、同一真实cutoff下同时保存未加预算条件的对照快照。

## 3. 人工穷举与真实历史小题验证

`group_budget_check.cpp`, seed20261229，700个人工n2..8实例，包含零生成量、相同比率、随机生成量/收费、紧松预算及mu=1..8M。对每个嵌套集合所有前缀排列及固定后缀，独立直接算真实账单，以最后任务归类。

- 5,321,700条完整前缀排列穷举；11,900个条件端点极值逐整数比较，零不一致。
- 3,227,152条预算可行路径检查新增整数credit乘B不超过真实预算剩余可收缩量，零违反。
- 3,375类预算不可能，4,713类正credit。人工极值与信用验证不将此类数字解释为真实题分数改善。

进一步 `group_last_budget_realcheck.py`: 同前次 `group_last_realcheck.py` 的相同30道既有历史精确小题、相同已知最优witness、同一模型参数，调用新的导出器而非旧；每个真实可行非witness排列均以Python Fraction核对类条件上界 

```
U0+constant−L_t >= T*(G/H−R/500000−C/B).
```

结果见 `group_last_budget_realcheck.log`：30根模型导出成功，31,497条真实非witness可行路线逐条确切审计零错误。原固定Joint+suffix/bridge核可裁掉134个t类（104个t>1），新核可裁142个t类（112个t>1），增加8个有效非平凡t类。独立新导出器发现25个前缀/末端对预算不可行、91个前缀/末端对正credit（含基准端点在内的统计，不一定均对应最后分歧候选）。**这是严格条件证书改善，不是实际提分。** 最终又用同一次root训练、同一根矩阵/对偶/模式、同一cutoff同时导出有/无budget两份快照做严格消融（`group_last_budget_same_root.log`）：每个t的新增界均不弱；18个t下界严格增强；原134类/104非平凡类、新142类/112非平凡类，故新增8个有效非平凡裁类确由预算极值+credit引起，而非根价格训练时间差异。

## 4. 复现

```
g++ -O3 -march=native -std=c++17 phase14/group_budget_check.cpp -o phase14/bin/group_budget_check
g++ -O3 -march=native -std=c++17 phase14/group_last_budget_root.cpp -o phase14/bin/group_last_budget_root
g++ -O3 -march=native -std=c++17 phase14/group_last_ap.cpp -o phase14/bin/group_last_ap
taskset -c 3 phase14/bin/group_budget_check
taskset -c 3 python phase14/group_last_budget_realcheck.py
```

仅小规模核验；本轮没有在正式盲测期间使用大规模算力。下一步是 `group_last_report.md` 的独立G−R弧AP+精确条件最低账单切线，避免根Joint模型本身很松时难以裁大规模类；若要结合新credit，不改变任何原价格且仍用严谨的整数截断即可。当前核也可用于固定真实前缀集合的候选搜索/修复，但尚未实现该构造和测分。
