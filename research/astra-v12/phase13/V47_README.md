# V13 参考基准：V47 与 V12 mixed 开发对照

- 原版只读源码来自用户仓库 `experiment/astra-v47` 的 e94b8478b1d92383bffd20d641d307b0020de49a，已在 `phase12/baseline_Astra_V47_reference.cpp` 原样保存并验证 Git blob 哈希。V13 仅新增独立派生入口：原 `I main(){using namespace routing;F(!g1())R 0;` 替换为 `I main(int argc,char**argv){using namespace routing;if(argc>2)bA=std::atof(argv[2]);if(argc>3)cM=std::strtoull(argv[3],nullptr,10);F(!g1())R 0;`，其余字节不变（该锚点在原始源码仅出现一次）。
- 编译：`g++ -std=c++20 -O2 -pipe phase13/baseline_V47_instrumented.cpp -o phase13/bin/v47ref`。原文件确有 C++20 位操作；此处保留原实现，不冒充 C++17 移植。
- 单例 smoke：D1-01，运行 `taskset -c 6 timeout 4.3s phase13/bin/v47ref auto 4.12 15076213 < phase12/dev/inputs/D1-01.in`，实际仓库评分器合法，分数45.1493403566，原 stdout 和评分输出见 v47_smoke.out/.log。二进制/派生/原版SHA256见 v47_hashes.log。

## 开发对照复现

不修改 V12 的冻结或盲集，在已知35开发例上两轮配对；**不是新的盲测**。
混合 baseline 仅为旧四原 V11 分支+旧仓库 V10 fallback，不等同908分完整源码。

从原工作区根目录：
```bash
taskset -c 6,7 python phase12/benchmark.py bench --data phase12/dev \
  --dest phase13/v47_vs_mixed_dev --baseline mixed \
  --candidate './phase13/bin/v47ref auto {limit} {seed}' \
  --workers 2 --internal 4.12 --external 4.30 --rounds 2 \
  > phase13/v47_vs_mixed_dev.log 2>&1
```
Python harness 与 scorer 均复用 V12 原实验。每轮一题两程序同逻辑核，首轮顺序按哈希，第二轮反序；种子15076213/21845899；每进程 RLIMIT_AS 256MiB；任何计时/非法/异常失败按0处理。测试与其他研究智能体并发，但独占 CPU6/7；不是官方时间硬件。保存 config.json、runs.csv、comparison.csv、summary.json 和全部 stdout/stderr。不同日期及CPU负载会改变限时搜索所得分，因此以本次配对为准，不能与 V12 原盲集数字直接跨配置比较。

S03 固定校准组的恢复资料另存 s03_recovery/。因缺48MB原包不声称复现 S03。

静态细查 C++20 依赖实际为 `bit_cast<uint64_t>(double)` 和 `countr_zero`（宏 wH）；源码其它 popcount 调用皆 GNU `__builtin_popcount* `，不构成 C++20 标准库依赖。V12 复现手册笼统提到 popcount 应据此澄清。

## 两轮开发结果（实际）

| 组 | mixed | V47 | 变化 |
|---|---:|---:|---:|
| 35题第一轮 | 1216.7996230263 | 1216.8614189505 | +0.0617959242 |
| 35题第二轮 | 1216.6609390709 | 1216.6437681149 | −0.0171709560 |
| 35题均分 | 1216.7302810486 | 1216.7525935327 | +0.0223124841 |
| 普通23题均分 | 795.1711113254 | 794.9684421521 | −0.2026691733 |
| 压力12题均分 | 421.5591697232 | 421.7841513806 | +0.2249816574 |

140/140 合法，零超时。最长墙钟 mixed 4.115226、V47 4.145910 s；峰 RSS 126104/88784 KiB，平均 CPU 3.296659/3.478723 s。全部 stdout SHA256、第二轮反序、种子与资源记录已由 v47_report.py 复查。逐题及资源见 v47_comparison.csv、v47_summary.json；普通和压力分开解释。35题折25题变化 +0.01593749，轮次符号反转；不能证明 V47 强于原 mixed。V47作为可独立编译的较新完整参考有意义，但本轮不得仅按开发集最优类别或特定样例调整基线并冒称普遍提升。mixed lattice 三题合计 −0.354575，tight三题合计 +0.416697 主要来自DS-05（+0.421307），fallback 20题合计+0.077470。前述分组仅用于诊断，不自动产生新版混合策略。

## 独立 C++17 兼容移植（不属于上述对照）

port_v47_to_cxx17.py 从 V47 的计时/seed派生参考生成 baseline_V47_cxx17.cpp，仅插入两个位操作兼容模板，修改一个宏和一处 bit_cast 调用；未改变搜索、预算、评分、种子、构造流程。bit_cast 等字节宽度、可平凡复制类型用 memcpy 复制对象表示；countr_zero 使用非零输入的相应GNU内建ctz并对0返回该无符号类型有效位宽，与C++20定义相符。在V47三处尾零调用均处理无符号整数，原bit_cast用于double→uint64_t。C++17 单文件如下编译：

```bash
g++ -std=c++17 -O2 -pipe phase13/baseline_V47_cxx17.cpp -o phase13/bin/v47ref17
```

实际编译成功。V47_compat_check.cpp 使用同一shim与std::bit_cast/countr_zero独立对比3,065,604次通过（记录 v47_compat_check.log）。原参考和 C++17 派生均默认无参数使用4.30内部秒数；正式对照始终传入4.12，若将来用于不带参数的竞赛提交，须独立设定安全默认时限、重测，不能假称当前研究参考已满足线上4.3s。

兼容验证使用同一15开发例（普通 D1-01,03,04,05 及11压力 DS-01..11，按结构覆盖而非按得分选择）、两固定种子、相同计时工具，两轮反序；不使用V12盲数据：
```bash
taskset -c 6,7 python phase12/benchmark.py bench --data phase12/dev \
 --dest phase13/v47_cxx17_vs_cxx20 \
 --baseline './phase13/bin/v47ref auto {limit} {seed}' \
 --candidate './phase13/bin/v47ref17 auto {limit} {seed}' \
 --select D1-01,D1-03,D1-04,D1-05,DS-01,DS-02,DS-03,DS-04,DS-05,DS-06,DS-07,DS-08,DS-09,DS-10,DS-11 \
 --workers 2 --internal 4.12 --external 4.30 --rounds 2
```

实际兼容配对：60/60合法，30对中14对stdout及得分完全一致；6个例子两轮stdout都相同：D1-04、DS-06、DS-07、DS-09、DS-10、DS-11。其余分数变化范围−0.051560665至+0.1368712214。C++20/17最长墙钟4.116296/4.116943 s，峰RSS80964/81016 KiB。两轮时钟搜索总分不同不能说明机械移植语义不同或质量提高；差异来自运行时间、代码生成、停止时刻均有可能。位操作证明和独立比较支持其机械兼容性，不证明两版每个限时输出一致。逐对数据及输出哈希见 v47_cxx17_comparison.csv、v47_cxx17_summary.json。
