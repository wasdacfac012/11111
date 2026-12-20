# Astra：跨区间预算组合

本轮接续 [上轮双指派复验](../astra-primal/README.md)。这里是研究原型和可复现实验，不是比赛提交稿。详见 [完整报告](REPORT.md)、[逐题对照](results/portfolio_summary_comparison.csv)、[同候选库消融](results/same_bank_blind.csv)。

## 起点与运行

- 控制：原样仓库 M04，固定 Git 提交 52f885044bb27829b851052b09c2416a88a349aa；沿用上轮的独立时钟/种子包装。
- 主候选：C++17，合法 M04 路线在线产生，之后在同一个 4.30 秒时钟内做跨段组合。不能从空文件运行，也不能以原始合成见证充当比赛起点。
- 独立转移原型：先对两个分隔区间交换各一项，再固定新成员集合精确修复。这是单独的压力测试，和主候选不混算。
- SHA 清单与协议在 results；运行时间取决于机器。任何只给单模块时钟的测试都不是完整提交性能。

编译：

    g++ -O3 -std=c++17 src/astra_portfolio.cpp -o portfolio
    g++ -O3 -std=c++17 transfer/astra_transfer.cpp -o transfer_solver
    g++ -O3 -std=c++17 tests/join_verify.cpp -o join_verify
    ./join_verify
    g++ -O3 -std=c++17 -Isrc sweep/astra_sweep.cpp -o sweep_solver

主候选接口：portfolio <在线合法路线文件> <模块秒数> <种子> <轮数，0为不限> <pair|one|nodebt|audit> <conflict|arc|weak|random> <候选带数> [0基半开l:r ...]。输入题面从标准输入读取；仅 stdout 输出排列。固定带参数用于复现小反例；audit 一次候选库内报告三种对照，不当作曾进入正式主时钟的版本。

文件库有正式盲测输入。也可用与 V12 一起保存的 Astra_V11_samples.py，配合 results 中随机盐重新生成：

    python3 tests/make_cases.py blind data_blind --generator ../astra-v12/old/Astra_V11_samples.py --seed "$(cat results/blind_salt.txt)"
    python3 tests/make_cases.py edge data_stress --generator ../astra-v12/old/Astra_V11_samples.py --seed "$(cat results/edge_salt.txt)"

在相同 M04 和原评分器可执行文件同目录、正式源经编译的情况下，复现实验：

    python3 tests/benchmark_portfolio.py data_blind/inputs new_runs --bin /path/to/bin --workers 4 --rounds 2 --mode portfolio --warm 3.70

M04 的 C++23 包装及原评分器见上轮归档的 src/m04_wrapper.cpp 和 tests/local_scorer.cpp。主原型和转移原型仅需 C++17。
