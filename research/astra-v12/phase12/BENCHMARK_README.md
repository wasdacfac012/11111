# Astra 后继研究 · 测试与复现

## 基准身份（不可混淆）

附件没有完整提交程序 `main_908.cpp`，并且 GitHub 的 `main` 递归树里没有该路径，直接读取返回 404。已只读检索仓库分支，找到两份完整原版：

- [jizhun.cpp, M04](https://github.com/wasdacfac012/11111/blob/52f885044bb27829b851052b09c2416a88a349aa/jizhun.cpp)，Git blob `40483822cd924e679ed1ee88d941fd8536d1d5e7`，本地原样 `baseline_jizhun_M04.cpp`，SHA256 `76c12e33b4befc467a2ff44a60c35101070c7d5c38ead1841d86ada43c7be81a`；项目仓库记录 S03 三种子 906.806543。
- [experiment/astra-v10 的 Astra_V10.cpp](https://github.com/wasdacfac012/11111/blob/21953246a2124b68b1e29331d2c795c530242eec/Astra_V10.cpp)，Git blob `385db5182e187a07703a10837c6d0993ea8002d2`，原样保存为 `baseline_Astra_V10.cpp`，SHA256 `16cfca0f1973a9f3f737b603082fb6317140d235703c2abd018ebe268f8fa84c`。2026-12-18 该提交记录 S03 首轮 906.885354、换序 906.984189，明显不是附件中 908.49 分的九分支实验 V10。

**本文混合基线 = 用户附件中四个原 V11 独立分支 + GitHub 2026-12-18 的完整 V10 作为其他类别 fallback。** 它不是完整 Astra V11，也不是原908代码。任何对比只以这台机器新实测的混合基线为参照，禁止称为官方分数增幅。附件源文件和仓库原始源文件都没有修改。M04/仓库V10 的 `*_instrumented.cpp` 由脚本生成，唯一改动是注入相同的内部时钟与程序种子；原版使用 C++20 的 bit_cast/countr_zero，所以只对旧完整基线以 C++20 编译。新算法和四个 V11 分支均为 C++17。

评分器 `local_scorer.cpp` 原样取得自 [用户仓库](https://github.com/wasdacfac012/11111/blob/52f885044bb27829b851052b09c2416a88a349aa/experiments/standard/local_scorer.cpp)，SHA256 `b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e`，与仓库旧研究记录一致。另用 Python 整数固定点计费、约束核验和独立评分复审每次合法结果。

## 数据集

当前目录通常为 `phase12`，同级 `old` 是用户 ZIP 的原始解压目录。

- `dev/`，35 例开发：23个沿旧模板独立新抽样，加12个新增压力测试。压力包括 500 全窗、500等费、500有中窗、450稠密前驱、500近Smith紧预算、480多链、500极窄窗、300风险与收益强正相关，另有2/9/12/70任务边界题。
- `historical/`，28例历史开发：从用户生成器 I/J 批次恢复，逐题 SHA256 与附件 `Astra_V11_逐题对照.csv` 完全吻合。原四分支分类结果28/28吻合（其他类取fallback）。
- `small_exact/`，112题2至8任务：独立纯Python随机生成、穷举739712个排列、117177个预算及约束可行解。对每条可行路线逐对费用表达与流式计费一致；使用60位Decimal原目标比较。每题最优排列通过仓库 C++ 评分器和独立评分审计，误差 < 5.1e-11。非正式盲测。
- 正式 blind 预定为另一独立种子的普通25题（V1的25个模板各一题）及12压力题，单独汇总。开发阶段只承诺种子哈希，不生成输入。承诺为 `blind_seed_commit.txt`；种子文件先存于临时目录，生成盲集后同时保存其真值及冻结记录。盲测只能供冻结算法评价；若结果驱动算法改变，必须换另一未见种子和新命名测试。

输入生成见证只供审计，绝对禁止作为求解程序输入。全部35+28见证已通过两套评分检查且整数费用与 manifest 一致。历史S03来自仓库大型二进制档案重新生成；本轮连接器只能读取UTF8文本，未读取该S03二进制档案，不能宣称复测S03。

## 编译

```bash
cd phase12
./build_baselines.sh
g++ -std=c++17 -O3 -march=native AstraBlockDP.cpp -o bin/blockdp3
g++ -std=c++17 -O3 -march=native stage_wrapper.cpp -o bin/stage_wrapper
```

四分支按照原 `Astra_V11.cpp` 文件头编译。原分流报告中，未提供旧 small 分支的确切N阈值，本地重建取 N<=18：再先检查全部任务比率相同、自由全窗，再按有效窗跨度、直接先驱图极大匹配链覆盖长度与 Smith 比率判定 lattice/tight。此分类不看案例编号、哈希和答案。分流 C++ 耗时计入混合程序的计时预算；未能证明与原旧分类器所有未知输入完全等价。

## 开发配对命令

```bash
python benchmark.py check-witnesses --data dev
python benchmark.py bench --data dev --dest trial --baseline mixed \
  --candidate './bin/blockdp3 auto {limit} {seed}' --rounds 1 --workers 3
```

保存 `config.json`、逐运行 `runs.csv`、逐题均分 `comparison.csv`、`summary.json`，每次原始stdout、stderr、输出SHA256，以及分支分类。开发允许一次或两轮，更短的内部时钟，仅用于决定下一步算法。

## 真实同次生成路径的组合原型

`stage_wrapper.cpp` 是 POSIX C++17 单核串行阶段管理器。它只接收原始题面：本次运行现场分流并求解基准，再将该次合法排列交给后阶段。通过内部真实评分保留两阶段中较好的合法路线。若第二阶段被内部总时限强杀，保留本次基线并在 stderr 记录；若没有合法输出或外部4.30秒超时，整个候选按0分。各阶段均是单线程、同CPU，继承硬地址空间限制；子程序AS额外限制240MiB以预留父进程。此原型依赖多个可执行文件/临时文件和 POSIX fork/exec，**不是可直接提交Codeforces的单文件**；如果某组合实测有明确效益，最终应把选定算法内嵌单文件再复测。

```bash
# 第一阶段目标2.0秒；第二阶段BlockDP动态领取剩余预算。
./bin/stage_wrapper auto 4.12 15076213 2.0 ./bin/blockdp3 blockdp 0 < dev/inputs/D1-01.in
# seedplain：适用于 optimizer 的 CLI = LIMIT SEED [seed_file]
# plain：CLI = LIMIT SEED；plain-auto = auto LIMIT SEED。
```

`blockdp_warm_bench.py` 使用已保存的开发基线路线测试后阶段潜力，故是**离线诊断**，不是独立求解，也不是正式组合计时。禁止以它的分数冒称限时独立程序结果。正式组合必须使用 `stage_wrapper` 或真正融合后的单程序。

## 冻结和盲测（仅当选定算法后）

以下是示例，优化器路径/阶段长度必须在冻结前决定；若此轮正式冻结使用另一候选，以该次 freeze.json 为准。

```bash
python benchmark.py freeze --dest freeze.json --baseline mixed --workers 4 --internal 4.12 \
  --candidate './bin/stage_wrapper auto {limit} {seed} 2.0 ./bin/blockdp3 blockdp 0' \
  --sources stage_wrapper.cpp AstraBlockDP.cpp baseline_classify.cpp \
            baseline_Astra_V10.cpp baseline_V10_instrumented.cpp ../old/Astra_V11.cpp local_scorer.cpp
python make_bench_data.py blind --dest blind --freeze freeze.json
python benchmark.py check-witnesses --data blind
python benchmark.py bench --data blind --dest formal --freeze freeze.json --workers 4 \
  --internal 4.12 --external 4.30 --rounds 2
```

freeze.json 锁定所有参与可执行文件 SHA256、生成器/实验器、源码文件、seed、程序命令、并发数、内部和外部时限。若候选是 `stage_wrapper`，自动包含子程序 classify、四分支、fallback 与指定 optimizer 的二进制；额外依赖须通过 `--extra-binaries` 锁定。盲测前后均核对哈希。正式盲集不能选择子集。每题运行两轮，第一轮顺序按哈希确定，第二轮严格交换程序运行顺序；两轮统一使用 15076213/21845899 程序种子。每个 worker 将每次求解绑定同一逻辑核，独立进程，地址空间严格 256MiB；从进程启动到输出墙钟 4.30 秒。任一 TIMEOUT/NONZERO/CRASH/MEMORY_FAIL/INVALID/AUDIT_ERROR 按0分记录。资源异常不自动从结果剔除。内存限制依赖实际执行环境的 Linux RLIMIT_AS；无法从所有信号精确区分 OOM 与其他异常时如实标作 CRASH/NONZERO，不猜测原因。

## 开发基线实测（非正式盲测）

35例开发集，同种子15076213、相同3路并发、一轮：

| 内部秒 | 35题总分 | 折算每25题 | 合法 | 最长墙钟秒 | 峰RSS KiB |
|---:|---:|---:|---:|---:|---:|
| 4.12 | 1217.0416951363 | 869.315496526 | 35/35 | 4.113973 | 137868 |
| 1.60 | 1213.7071197619 | 866.933656973 | 35/35 | 1.733594 | 100320 |
| 2.00 | 1214.9313939137 | 867.808138510 | 35/35 | 1.992359 | 104632 |

3批均运行在其他开发agent活动期，不作为正式盲测。对应目录 `dev_baseline/`, `dev_baseline_160/`, `dev_baseline_200/`。后阶段如果以2秒基线起步，至少弥补35题合计2.1103012226分才可能达到4.12秒基线。

## 实际正式冻结记录

本轮使用同一共同盲集，两个候选都先锁定，不在A结果后挑选B：

```bash
python make_bench_data.py blind --dest blind --freeze freeze_A.json --freeze freeze_B.json
python benchmark.py check-witnesses --data blind
python benchmark.py bench --data blind --dest formal_A --freeze freeze_A.json --workers 4 --internal 4.12 --external 4.30 --rounds 2
python benchmark.py bench --data blind --dest formal_B --freeze freeze_B.json --workers 4 --internal 4.12 --external 4.30 --rounds 2
```

以上为命令口径；已存在的blind/results不得覆盖，重跑要换输出路径。freeze文件中的绝对路径对应本次执行环境；迁移到新机器须重建可执行文件、更新路径并保存新的运行环境记录，不能继续声称本机的原二进制哈希。已公开本次盲种子，不应再次作为未来盲集。

另在冻结后只读发现仓库完整 [Astra_V47.cpp](https://github.com/wasdacfac012/11111/blob/e94b8478b1d92383bffd20d641d307b0020de49a/Astra_V47.cpp)，提交说明S03三轮均分907.608231，不是附件声称的908.49完整V10。原样保存 baseline_Astra_V47_reference.cpp，SHA256 4919143ed09598e61f92ee688212e65a5159d5c14b50d66c08a4f9b10d0a0f8f；该发现发生在正式冻结后，未更换任何基线，供下一阶段参考。本次盲测结论见 FORMAL_RESULTS.md。
