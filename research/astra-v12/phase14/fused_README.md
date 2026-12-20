# Fused：单文件 Tide + 原始四个 V11 成熟分支的独立派生

**用途：** AstraTide 单文件已在窄链使用精确整数切面、V13、rolling，但一般宽度回退为 V10，而正式 POSIX mixed 使用四种原 V11 分支（flat/free/lattice/tight）+ V10。Fused 进一步在同一进程保留这套成熟分类和原分支内部搜索。此为独立派生，不修改 AstraTide.cpp、原V11或任何冻结正式程序。新正式盲测须另行锁定。

## 构建

从仓库根执行：

    python phase14/fused_make.py
    g++ -O3 -std=c++17 -march=native phase14/fused.cpp -o phase14/bin/fused
    ./phase14/bin/fused 4.05 15076213 < input.in

接口与 Tide 一致，argv1=总内部秒数（不超过4.05；默认4.05），argv2=seed（默认15076213）。**不带 auto 参数**，无外部文件或程序依赖。

生成器读取只读 phase14/AstraTide.cpp 和 old/Astra_V11.cpp，以四个原 ASTRA_PART 区段为源并断言唯一改动锚点。得到完整单文件 fused.cpp（约372KiB）。所有标准头/内核 SIMD 头只在全局 include。独立四命名空间 fused_part1..4 各自持有原变量、静态表、RNG及内部算法。分支内部搜索、参数、布局及原可行性复评保持原语义；未融合不同分支的状态、束宽或随机策略。

## 单次结构判别与模型传递

1. Tide 原精确 parser 只运行一次。已求出的 Lo/Hi、闭包、原前驱/后继、gain/risk、输出量、价格、固定费、硬预算、topo 等由类型化赋值向被选择的一个分支传递。原各分支解析器是同一项目核心；未重复解析或伪造输入。
2. fused_dispatch::classify 与 phase12/baseline_classify.cpp 保持同构：n<=18回退V10、等费比flat、无前驱且全窗free、满足原 direct-chain/窗口比例/预算条件lattice、near-Smith且最大活动窗数满足条件tight，否则V10。仅依赖通用原模型统计，不使用文件名、输入指纹、预存输出。
3. 每次运行只判一次 mature 分支。Tide 的精确前处理若已有严格证明，就不运行该分支；否则 mature 只运行该分支一次（V10亦只一次）。窄链原精确/rolling流程不改。四个 V11 原入口不再重读输入，计时器在显式复制前启动；用本次余时、seed与原4号参数2.35。原 writeBest 的严格内部自评保持，但取消 printf 只返回原 ans 到内存，Tide 再用原约束、真实硬预算和严格指数区间接纳；全程序只最终输出一条合法排列。
4. 若被选分支返回失败，不偷偷换另一成熟分支；Tide保留已经存在的合法见证，若无合法见证则原样报告失败。此纪律避免根据特定测试点回退。

GCC push/pop 控制各分支原数值行为：flat 局部 fast-math，free fp-contract=fast 且 x86 prefer-vector-width=512。尝试给 lattice 段分别使用原 standalone 的 generic arch=x86-64：在整个 TU 先 -march=native include SIMD header 的情况下，GCC14 的 always_inline SSE intrinsic 因 target option mismatch 编译失败。最终删除该 generic pragma，使用统一 native + 原 lattice 内部 target attribute；原数值公式与求解流程仍保持，**不保证机器码、浮点并列选择、限时搜索路线与独立二进制逐字一致**。旧编译失败方向如实记录，未将现存旧binary误认为新版。本版本最终重新编译成功后才做烟测。

## 静态与实际内存

最终链接 (GNU size)：

text=1,177,650 bytes，data=1,944 bytes，BSS=47,226,192 bytes（约45MiB），总 dec=48,405,786 bytes。Tide BSS=38,792,104 bytes；每个原V11分支的静态量约2.1MB。因此隔离符号增加约8.43MB BSS，无需危险的类型别名、共享可变数组、手工覆盖静态内存。只有所选分支的实际矩阵和工作空间被访问，Linux 的匿名零页按需触页；但整个BSS占虚拟地址空间。未选分支 vector 对象可能静态初始化，成本小。所有动态搜索仍受原本各自工程限制及外部时限。

单进程，无 fork、exec、临时文件、外部求解器或预存见证；仅 C++17 + GNU 本地编译器内建/原 SIMD 依赖。真实内存取决于所选分支的动态状态；不能用45MiB BSS就宣称所有实例严格不会超256MiB。外部 RLIMIT_AS=256MiB 真实保护和记录。

## 开发烟测（非新增盲测）

CPU4，同一原评分器与独立整数账单验证，内部4.05s，外部4.3s，256MiB。每个所选分支的 classifier 结果均与独立原 classifier 完全相同；逐次原stdout/stderr、资源和得分见 fused_smoke/runs.csv 与 fused_check.log。

| 已揭晓旧例 | 分支 | 实际评分 | 外部秒 | RSS KiB | 证书 |
|---|---|---:|---:|---:|---|
| D1-01 | free | 45.1441884420 | 3.825526 | 45564 | 未证 |
| D1-02 | flat | 45.2896442854 | 3.961296 | 51352 | 未证 |
| D1-03 | lattice | 34.0777586911 | 3.880324 | 90464 | 未证 |
| D1-05 | tight | 27.7330008760 | 3.684538 | 127836 | 未证 |
| C13-08 | v10repo | 20.4327615587 | 3.268451 | 55180 | 原问题严格GLOBAL_OPTIMUM |

5/5合法、零外部失败，峰RSS127836KiB、最长3.961296s。D1-01 原 Tide warm_single 先前烟测 V10 为45.0983801577，本 fused 恢复原成熟 free 示例45.1441884420；这只是已公开开发题上的工程预期复现，**不称正式统计提分**。C13-08 继续利用同次成熟见证严格证最优，说明新成熟入口没有破坏窄链流程。四个分类分支全部真实执行，本次不以两题通过外推所有输入。

复现测试：

    taskset -c 4 python phase14/fused_check.py

代码/二进制已锁定，见 fused.sha256。它不是此前正式 Tide 或正式 POSIX 组合器的同源等价打包，应只使用本 fused 自己的新独立盲测结果评价。
