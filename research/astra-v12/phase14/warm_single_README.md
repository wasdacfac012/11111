# V14 独立单文件、单进程 C++17（**非正式盲测版本**）

用户要求最终能单线程运行；V14 正式候选是 POSIX 串行组合研究包装器，不能直接当作 Codeforces 单文件提交。此版在正式候选已经锁定后独立实现，无子进程、无临时文件、无外部求解器。源文件 `phase14/warm_single.cpp`（约137 KiB），直接编译：

```sh
g++ -O3 -std=c++17 -march=native phase14/warm_single.cpp -o phase14/bin/warm_single
./phase14/bin/warm_single 4.05 15076213 < instance.in
# 不给参数，默认内部总4.05秒 + 固定seed15076213
./phase14/bin/warm_single < instance.in
```

原始输入只读一次，通过 `routing::AstraTextReader` 做严格固定点检查和前驱闭包。V10求解器的全局结构在独立命名空间，显式类型化赋值：任务数、基础收益、固定账单、Token/费、原收紧窗、邻接/闭包、增益风险、拓扑序。原 V10 计时器在进入成熟阶段前重置为本阶段起点，两处历史硬编码时限改为依实际可用预算的上限。V10 原 C++20 bit_cast/countr_zero 使用同样 C++17 shim，其搜索函数不复制外部参赛者代码。

最小链覆盖来自完整传递闭包；窄链先 V13 完整图限时探测，若证最优直接返回。用同一内存内冠军排列供成熟 V10 的 bs() 接纳。如果完整图已存在且还未证明，用成熟结果作真实 warm 再重建精确图；未能建图且 k<=4 可再用全局滚动标量核，最后严格原约束与预算复评。所有候选替换使用严格指数区间，并在 V13 原严格完整证证明成立时允许合法全局最优路线。一般宽度则成熟 V10 fallback，**不等于四V11支+V10 mixed**。

内存控制：同进程 V10 静态数组可能留在RSS，所以 V13 图顶点cap 180k、last-state 600k、活标签240k、trace1.5m、cut24MiB（比冻结POSIX方案更保守）；每次 exact probe 完成/截断之后释放图/trace，调用同一进程成熟 V10；完成成熟阶段后 glibc 平台可用 malloc_trim 返还空闲heap页，然后 warm exact/rolling。静态BSS 38,791,976字节，非完整RSS上界；运行外部4.3s/256MiB实际限制验证。单进程算法不保证在任何可能的NP-hard输入都能完整求解；成熟算法超时/无可行路线风险还需更广泛测试。

**重要：** 时间策略、内存cap、原分类器、成熟选择均与冻结组合器不完全相同。因此该单文件是另一个可实际使用原型，不得把 V14 正式双轮盲测结果记给它。正式结果仍只属于 `phase14/bin/warm_portfolio_frozen`及全部锁定子程序。

组装可复现：
```
python phase14/warm_make_single.py
g++ -O3 -std=c++17 -march=native phase14/warm_single.cpp -o phase14/bin/warm_single
taskset -c 4 python phase14/warm_single_check.py
```
生成器从原始只读各源码拼接并作唯一锚点断言，去掉原CLI、文件式 warm 输入/输出、fork，内嵌新 driver（`warm_single_driver.inc`），不修改冻结文件。实际源码 `warm_single.cpp`中无 fork/exec/mkdtemp/tmpfile/rename/ifstream/ofstream 调用；原 parser 保持标准输入。

## 实际验证（非正式盲）

CPU4，单运行4.05s内部、4.3s外部、256MiB RLIMIT_AS，统一原仓库 scorer，再按原整数模型/60位Decimal独立检验。112既有小例来自 phase12/small_exact（所有原真值由独立全排列/精确方法保存），本单文件 **112/112严格GLOBAL_OPTIMUM，十进制真值精确相同**。另7个已经公开的旧开发大例，全合法。实际119/119，零外部失败，峰RSS 84680KiB，最长大例 3.959761s。逐题输出、stderr和资源见 `warm_single_check/runs.csv`，日志 `warm_single_check.log`。

| 已揭晓开发案例 | 单文件真实评分 | 外部wall(s) | RSS KiB | 证明 |
|---|---:|---:|---:|---|
| C13-03 (500, 2链) | 21.7716957663 | 0.128719 | 32568 | 原全局最优 |
| C13-07 (500, 3链宽窗) | 20.9966790802 | 0.725274 | 60856 | 未证 |
| C13-08 (500, 3链紧预算) | 20.4327615587 | 3.282676 | 64716 | 真实同次warm后原全局最优 |
| C13-12 (500, 4链等费) | 31.1925608965 | 3.293030 | 82712 | 未证 |
| R05 (500, 3链全窗) | 25.4436261446 | 1.717333 | 69392 | 未证 |
| D1-01 (普通宽度453) | 45.0983801577 | 3.953999 | 78688 | 未证 |
| DS-06 (压力宽度12) | 29.6424412434 | 3.959761 | 84680 | 未证 |

C13-08保留了实际 warm-plus-proof 的研究收益；C13-12保留滚动收益。但 D1-01 比冻结正方案的原成熟 free 分支烟测45.1441884420略弱，明确表明仅单进程 V10 fallback 尚不足以等价替换 mixed。下一步是把四原成熟分支也做模块化、逐个改成可传入实时 champion 的 in-process 接口，并在重新冻结独立盲集检验。不能以这7例证明通用优越性。
