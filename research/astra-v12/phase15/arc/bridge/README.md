# 跨父路的有向理想桥

## 结构与算法

给定 m 条合法父路，将每个父路的每个长度 t 前缀表示为 k 条强制链上的进度向量。相同向量自动合并，即使对应的末任务不同。每个锚点保存按末任务分类的切线值。始终允许所有原父路边。

从父路 X 的前缀 I=X[:i]，对另一条父路 Y，求最小 j 使 J=Y[:j] 严格包含 I。按 i 增长只需维护 I 在 Y 中最大索引，j=max(i+1,1+最大索引)。令进度差 d=q(J)−q(I)，体积 V=∏(1+dₐ)。若 V 超限或活跃链超过 15，略去该桥；否则继续沿 Y 延长至最大可承受前缀 K=Y[:e]。利用混合进制在 I 到 K 的每个中间进度向量、每个末链上做 Bellman，允许原顺序之外的任意链间交错，但必须满足真实前驱和位置窗。将过程中到达的每个 Y[:h]，j≤h≤e，按末任务更新锚点。各桥不在中间自动合并，只允许在指定锚点出入。依次按前缀长度增长，全图无环。

固定三条父路中真分最好的切点 H=Q+G，按上一目录 carry 的有符号 128 位整数目标 W 计费。每次计算下一项使用本进度对应的精确累计输出。加入新项的全部未来贡献只依赖当前已访集合、末项，故递推精确求得上面定义的图中放宽账单上限的最大 W。每个终点末任务还原冠军路径，重新按真实预算和分数验收，保留合法父路。如果整图算完且 Wmax 等于参照 W，其覆盖范围内无真分严格提升。若大于，超预算或目标弯曲都可能导致无改进。该结论不是原问题全局最优证。

每个非空桥记活跃维数 b、长度 h、体积 V、锚点源末项目数 l。构建前驱表 O(h²)，格点 O(Vb²+bl)，回溯与更新锚点的额外量至多 O(hb(h+k))。总桥请求数 O(m²n)，加载锚点 O(m²nk)，原父路转移 O(mnk)，另有预处理链覆盖。共享的 DP 工作区 O(15 max V)，锚点与路径 O(mnk·max h)，输入预处理 O(n²)。默认实验给每桥 4096 个格点，活跃维数不超过 12。不能因固定体积有多项式开销就推断可精确解全图。

## 复现与结论

    cd phase15/arc/bridge
    taskset -c 2 g++ -std=c++17 -O3 -march=native bridge.cpp -o /tmp/p15bridge
    taskset -c 2 python -B check.py /tmp/p15bridge

小例使用 112 个 n=2..8 的种子，体积各取 4 和 64。独立全排列检查法从每个排列的实际前缀集合判定能否在桥端点网络跳达终点，逐排列计算 W，包括超支排列。224 组、含重复体积 1,479,424 个排列，其中符合 80,583 个。证书、真分、校验均通过。脚本从独立程序导出的桥端点记录恢复给定搜索域，不验证每次选择是否为最大可承受端点。首次编译的函数名与输入弧矩阵冲突，已改名后重编。

15 个历史开发题，三父路。S03 使用 Fused 开发第一轮和历史 macro 两轮 control，其余使用保存的旧基线、cold、arrival。均为额外算力的开发诊断。CPU2、4.3 秒、256MiB 外限，最长 0.783 秒，最高子进程报告 RSS 72,376 KiB（含 fork 后继承的父进程高水位）。总计 38,064,436 个格点、112,565,880 个末端标签。全部合法无超时，真分均未超最佳父路。14/15 个同切线受限最优，唯一例外 D2-20。S03 的五个大多链题共 10,675,940 个格点、52,734,929 个标签，均严格等值。13,770 次请求中 10,119 次因体积或维数超限被跳过，已完成 3,651 个桥，最长仅 20，说明跨越不同进度盆地的路径很可能没有覆盖。停止扩大局部桥的参数试验。

## 文献与迁移

- [Revisiting dynamic programming for precedence-constrained traveling salesman problem and its time-dependent generalization](https://www.sciencedirect.com/science/article/abs/pii/S0377221718305265)。处理顺序依赖集合与单调累计操作的 Bellman 最优性。这里线性切片可以精确递推，硬预算和真分不能靠一个标量代表。完整理想数最坏 2ⁿ，矩形限制降低算量的代价是漏解。
- [On Complexity of the Optimal Recombination for the Travelling Salesman Problem](https://ofim.oscsbras.ru/~eremeev/PAPERS.MAT/tsp_recomb.pdf)。传统最优重组严格限制父弧来源，难以保证普通实例上的高效全局重组。这里切换为父路集合端点，桥内允许全新的弧，故不能将其复杂度结论直接移作本算法定理。
- [Optimal Recombination and Adaptive Restarts Improve GA Performance on the Asymmetric TSP](https://www.cmap.polytechnique.fr/~nikolaus.hansen/proceedings/2021/GECCO/companion/companion_files/p29-eremeev.pdf)。通过枚举兼容环进行父弧重组。最坏仍须指数个组合，且本题额外的时间窗、前驱对跨段拼接有影响，故改为强制链进度矩形内精确枚举和支配。
