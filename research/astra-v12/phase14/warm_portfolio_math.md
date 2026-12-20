# V14 结构判别与同次合法见证的顺序型 anytime 组合器

## 1. 动机、贡献边界

V13 的完整稀疏链进度图已经证明一批窄链实例全局最优，却在宽窗图超限时直接回落到弱得多的 V12 见证；有完整图的 C13-08 又因早期 incumbent 差而无法及时证明。新组合器不是加宽束宽，也不是用历史答案喂求解器，而是将**完整图是否成立、精确终止、同一次运行的成熟见证、滚动标量图**明确作为不同的算法状态。目标是先获得真实可行高质量下界，必要时以它激活精确剪枝，难图则优先保障成熟基线。

V14 仍非一般 NP-hard 原问题的多项式精确解。窄链全局证明来自 V13 的预算投影和条件后缀上界，不来自“选了两个版本中分数更大的一条”。滚动标量核的根上界不是全局最优证明。宽度大的普通题仍由原成熟家族求解，未声称已在这类题发生算法突破。

## 2. 严格模型和接纳

任务集合为 V；零基位置 t，原窗 [Lo_i,Hi_i]，原前驱集合 Pred_i。合法排列 p=(p_0,...,p_{n-1}) 满足原窗/前驱、每任务恰好一次。定义：

* Q = 固定基础质量毫单位和。
* X(p)=Q+sum_{t>=1} G_{p_{t-1},p_t}。
* R(p)=sum_{t>=1} R_{p_{t-1},p_t}。
* C(p)=C0+sum_t p^{in}_{p_t} sum_{s<t} o_{p_s}，C<=B。
* S(p)=100 X/(Q+100000(n-1)) exp(-C/B-R/500000)。

特例 n=1 且 Q=0 的质量分母/分子都按 1 处理。原始固定点解析与原约束检查直接用只读 `old/AstraJoint.cpp` 内的输入和 evaluator。每条窄链候选都重新读完整排列、拒绝重复任务/非法 token/额外 token/非 n 个任务，原整数账单不超过硬预算才能进入比较。其合法性与子求解器声称的分数完全无关。

令 P=2^56。V12 经过验证的 `astra_pareto::exp_interval(C,R,B)` 返回 E_lo,E_hi 满足 E_lo <= P exp(-C/B-R/500000) <= E_hi。定义 I(p)=[X E_lo, X E_hi]。同一输入具有相同正归一化因子，故：

**定理（在线保守替换）。** 设 p 是已验证合法见证、q 是新合法见证。若 I(q).lo > I(p).hi，则严格 S(q)>S(p)，可以换 q；若区间重叠，保留 p（允许错过极小的真实收益）。若一个完成的完整 V13 搜索严格证明 q 为原问题的某个全局最优，而且其区间不与 p 的已证下界矛盾，则可直接用 q。理论上 q 不可能比合法 p 差。反之，如果子程序的所谓证明与 p 冲突，则不能据它声明组合器全局最优。

**证明。** 区间按同一正因子缩放真实分数。I(q).lo > I(p).hi 推出 q 的真实分数严格大于 p，且 q 已由原检查器满足全部硬约束。全局最优分支的证明由完备性给出，非来自浮点比较。归纳每次接纳即得到：一旦产生合法见证，后续接纳永不严格降低真实分数、也不破坏合法性。□

此保证**只相对于同次短预算阶段实际得到的见证**；不保证优于另一次完整4.12秒成熟算法。资源分给新算法可能损失成熟搜索时间，必须两轮配对测试。

## 3. 算法流程（冻结实现）

命令 `phase14/bin/warm_portfolio_frozen auto LIMIT SEED`，实际默认 LIMIT=4.12，会 clamp 到最多4.12。可选 argv4 为另一个 rolling 的可执行路径（本轮盲测不用）。所有可执行依赖相对 wrapper 二进制目录解析，不依赖当前工作目录。合法输入、同次中间排列和 atomic checkpoint 写入 mkdtemp 临时目录，退出前清理，不访问历史输入哈希、答案或文件。

```
classify original input (old input-only branch rule; obtain chain-cover size)
if classifier's cover size >16:
    exec appropriate mature branch using all remaining internal time
    return its output (no global certificate, trivial upper 100)

strictly parse input independently
best := none
probe := V13 full sparse-only, with total first-stage deadline max .55s
if probe yields legal witness:
    best := strictly accept(probe)
    graph_ready := the COMPLETE sparse legal graph and exact budget tables finished
if probe has strict original GLOBAL_OPTIMUM:
    return that legal optimal route

if best exists and graph_ready: reserve .75s for warm exact
else if best exists and direct width 2..4 and rolling exists: reserve 1.05s
else: reserve 0

run mature branch till stage limit
    repository V10 derivative reads best (if present), calls its own bs()
    writes each newly accepted feasible incumbent via atomic checkpoint
    other mature branches unchanged and emit ordinary final route
independently validate and conservatively accept best legal mature output/checkpoint

if graph_ready and >=.12s remains:
    run V13 sparse-only using best as real warm route, use remaining time
    accept true feasible improvement/strict full-graph proof
else if width 2..4 and rolling exists and >=.12s remains:
    run frozen implicit rolling scalar algorithm with best, true bill
    independently accept strict real improvement (never declare exact)
return best
```

Classifier measures chain cover on direct DAG; true poset min chain cover can be smaller via transitive arcs. If direct width>16, ignoring possible narrower closure only limits applicability of exact stage, never invalidates a proof. Graph-ready is obtained by building the **actual** full reachable graph with original windows, not by multiplying chain lengths (which was V12 bottleneck). A failed graph never enters old label-DP fall back in this probe. This is the novelty of the online structural scheduler: avoid exhausting the remaining time on a known failed representation and allow a good actual solution to make exact search cheaply finish.

Time accounting: classifier/probe/first/second all count against parent steady-clock deadline, with 0.08s/0.025s exit guard for final stage. Probe's setup cap is min(65% of its internal budget, budget−0.025s), charge training 35% of remaining internal budget then exact search. Stage run deadlines are absolute parent times; subprograms receive their available remaining budget. Any overlong child is killed, then verified previous witness is kept. If no route ever validates, exit nonzero (count zero externally). Wide mode replaces process via exec with remaining time (no duplicate parser, extra parent memory or artificial child kill). Outer scorer/time harness still authoritative.

The 0.55/0.75/1.05s allowances are a single coarse engineering allocation, not optimized by repeated parameter search. They expose the algorithmic stages while allowing mature search to receive the majority of 4.12s on unresolved instances. Their transfer to all distributions remains experimental.

## 4. Proof and complexity

V13 probe is generated from the complete V13 source by only renaming its original main. `warm_chain_probe.cpp` defines a narrower entry:
- attempts full graph; if graph cap interrupts (stated part of method), returns actual warm/EDF witness and trivial root UB 100, no proof;
- if complete graph, inherits exact minbill forward/backward edge projection, multiple nonnegative budget-price tables, nonlinear score tangent envelope, strict Pareto/affine label handling;
- complete Pareto search has original globally valid certificate only if original full graph was completed, no interruption, feasible witness exists, and all other numerical interval upper endpoints are no greater than best lower.
- partial graph never passed to search. The exact proof is distinct from rounded scalar optimum or mature heuristic finish.

With k chains, N tasks, U reachable progress vertices, W possible (progress,last) states, F arcs of the last-state graph (F<=kW), d price tables, chain graph build O(k² U+N³), cost trim and scalar suffix O(kU+dF), label search exponential in worst case. Memory O(kU+dW+labels+trace). This is V13 representation. Rolling takes the same global progress geometry implicitly in layers, storage = active layers plus reconstruction trace/checkpoints, scalar optimal subject to its relaxation; see rolling proof and validation documentation. A resumed exact stage rebuilds the full graph; no claim of memory reuse yet. Consequently repeated exact setup can cost close to two complete graph builds, a reason to require actual graph-ready. Exact proof remains unaffected by duplicate work.

Portfolio extra work: one classifier, one short full graph probe, at most one mature branch and one warm exact/rolling. Strict candidate validation and integer interval comparison O(N) after input parsing O(N²+M). The external overall algorithm remains time-limited heuristic on arbitrary width. Timing-only scheduling not a theoretical complexity improvement in general, but avoids huge useless fallback label search and uses improved witnesses in much tighter pruning.

## 5. Memory, timing, reproducibility

C++17 binaries (including repository V10 derivative): build flags in `warm_build.sh`. Mature V11 original four branches compile with the flags in `phase12/build_baselines.sh`. New wrapper inherits `phase12/stage_wrapper.cpp` POSIX process-control and reserves child RLIMIT_AS=240 MiB; external 256MiB address-space cap per process. At most one child executes at a time, parent waits with usleep; no parallel solve inside a run. Parent executable BSS 5,204,008 bytes; actual parent/child mappings and allocator overhead matter, and per-process RLIMIT_AS does NOT mathematically guarantee aggregate process-tree RSS <256MiB. The 16MiB reservation is an engineering safety margin, and wait4 max-RSS includes child peaks but not simultaneous sum. Need report actual external RSS plus child-stage measurements, not prove resource guarantee from cap. POSIX subprocess scheduling, temporary files and multiple source binaries are research harness, not a ready Codeforces one-file submission.

The V10 derivative has only: (1) two portable C++17 bit-operation shims from already verified V47 adaptation (memcpy bit_cast, __builtin_ctz with defined zero behavior), (2) optional same-run warm path passed to original bs() after original read, (3) atomic checkpoint on accepted legal incumbent, (4) cap two hardcoded 4.20/3.92s phases by current bA (to allow short stage). Source generation in `warm_make_v10.py`. This is intentionally not an assertion of byte-identical or time-identical output to old C++20 V10; warm starting and deadline repair change search trajectory. Other branches are original frozen binaries unchanged. None modifies original main_908 or existing submitted source.

The precise freeze hashes are in `warm_frozen.sha256`; successful check was performed after locking. `warm_rolling_frozen.cpp` is byte-equal to validated rolling base at freeze, and its binary was copied from rolling agent's checked base. The wrapper emits top-level JSON after its narrow phases; broad exec emits trivial upper 100 and lower 0 without claiming yet-computed score before replacing itself. For narrow, aggregate score_lo rounded downward to 1e-10 by exact integers; child decimal upper reported conservatively +1e-9 (raw certificates preserved in log), min of completed valid upper tables, at most 100. If aggregate bound conflicts with a known legitimate score by >1e-8, mark conflict, no proof and fall back to upper100. The raw subsolver strict intervals, not a 12-decimal printed upper, are proof basis.

## 6. Development observations, not independent blind

Actual final smoke outputs saved in `warm_final_smoke/`; old V13 formal cases used here have already been disclosed, therefore only development examples, cannot claim new blindness. Internal4.12, external4.30, CPU4, seed15076213; no official test or prior optimal route was input.

| Case | original V13 score | live probe (final frozen) | mature stage (same run) | combined | total wall | final certificate |
|---|---:|---:|---:|---:|---:|---|
| C13-08 | 20.376216 | 20.376216084354 | 20.432761558743 | 20.432761558743 | 3.348463s | strict GLOBAL_OPTIMUM |
| C13-12 | 26.753578 | 26.753578357330 | 30.962446471058 | 31.192560896472 | 3.121027s | root UB31.192562492400, no global proof |
| D1-01 | N/A | skipped | mature-only direct | 45.1441884420 | overhead .017867s (solve not timed in smoke wrapper) | UB100, no proof |

C13-08: first short full-graph attempt has certified upper about20.436011; matured solution reaches20.432761558743, then fresh small full graph run with that same-run witness proves global optimality. This establishes a constructive relationship between actual integer-feasible witness and V13 certified search, rather than just reporting smaller upper value. C13-12: compared to mature stage actual outcome, score rises +0.230114425414. New rolling scalar witness feasible equals all costs because tasks' ratio fixed; tight upper gap approx1.596e-6 but still no global proof.

Earlier development (before freeze) R02 fast exact21.033927 in .083s; C13-07 complete graph overflow but mature and rolling same-run21−.003321=20.996679 (ties old mixed), R05 N500 full-window 3-chain final25.443626 (old V13 21.909254); not count them as formal blind improvements, and not compare cross-machine or across time budgets as paired evidence.

Formal independent 12 targeted +12 ordinary newly seeded cases by another agent are generated only after the full freeze. See `phase14/benchmark/PROTOCOL.md` and formal output when complete. No formal data used to modify this frozen candidate.

## 7. 已完成独立冻结正式对照（2026-12-20）

正式 run 全120次均有效，无外部时间/内存失败，独立12 targeted +12 ordinary，双轮反序。以下均为同组每题两轮均值后求和（不是官方分）：

| 组 | mixed | V13 | V14 | V14−mixed | V14−V13 |
|---|---:|---:|---:|---:|---:|
| 12定向链 | 288.9351686736 | 276.1212418552 | 289.25876013125 | +0.32359145765 | +13.13751827605 |
| 12普通 | 389.87723761485 | 不比较 | 389.75622667305 | −0.12101094180 | 不比较 |
| 24合并（混合分布，仅描述） | 678.81240628845 | 不比较 | 679.01498680430 | +0.20258051585 | 不比较 |

定向链6个两轮均严格全局证，V13同为6个；但 V14 真实得分相比 V13 为5胜7平0负，恢复图失败导致的明显损失。对成熟 mixed 为1胜10平1负，C14-11 (500、4链中窗等费) +0.3236478288；C14-08 (500、3链极紧) −0.00005637115。12定向链上，把所有合法报告中最紧逐题上界合计减本程序得分，剩余总间隙仅0.0002446650377176951；这个值包含其他求解器报告的可核验上界，**不是所有剩余题已严格证明**。对普通组大多数只能提供原100平凡上界，普通真实分数5胜3平4负且总分略低，说明新方法仅解决窄链结构瓶颈而未突破一般宽度。24组合提升折25题约0.2110 仅是描述不同分层混合分布，不能外推官方。

正式完整逐题数据见 `phase14/benchmark/formal/comparison.csv`，原120次输出 `runs.csv`与独立 scorer 记录，parent阶段/子阶段精确声明与观测合法分数无冲突（166报告、0矛盾，仅必要审计）。V14总体最大wall 4.1131611s、最大实测RSS120440KiB、平均CPU2.7949535s；mixed相应为4.1168950s、122248KiB、3.0304666s。

本轮冻结候选未修改，独立单进程版本另见 `warm_single_README.md`。不将它后验烟测当正式盲测。
