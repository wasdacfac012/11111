# Astra V14 多任务路由研究

请先阅读上一级的 [总报告](../Astra_V14_研究报告.md)。研究分支沿用旧目录以保留源码的相对引用。所有命令从含 old、phase12、phase13、phase14 的目录运行。实验环境为 Linux、GCC、Python 3.12、NumPy。独立 C++ 求解器只需支持 GNU 扩展的 G++17，不需要 Python 或预设路线。部分开发诊断另需 SciPy，复现旧混合基线时保留它原用的 C++20 编译选项。

## 直接运行

    mkdir -p phase14/bin
    g++ -O3 -std=c++17 -march=native phase14/fused.cpp -o phase14/bin/fused
    phase14/bin/fused 4.05 15076213 < instance.in > answer.out 2> run.log

只读题面，标准输出为一基排列。两个可选参数为内部秒数、种子。未提交比赛。时限为软截止，建议另用外部 4.3 秒、256 MiB 校验。该源码封装了用户已有四个独立分支，无法据此复原完整 908。更小的独立原型 AstraTide.cpp 只含 V10 回退。两者均只有一个执行线程。若要从已有源码组装可在副本顺序执行 warm_make_single.py、build_tide.py、fused_make.py。实际参与三套冻结实验的源码、命令和散列优先于其他探索版本。

## 三批独立对照

|目录|主候选|内容|
|---|---|---|
|benchmark|warm_portfolio.cpp|顺序子进程，首批12链+12普通，FORMAL_RESULTS.md|
|tide|AstraTide.cpp|单进程 Price+稀疏图+滚动+V10，第二批12链+12普通|
|fusion|fused.cpp|再加入四个用户成熟分支，第三批12链+24普通|

- 每个目录下均有 PROTOCOL.md、freeze.json、生成脚本、输入清单与揭露密钥、formal/runs.csv、formal/comparison.csv、各轮 stdout/stderr。paired_gaps.csv 合并正式分数与另算的界，cohort_totals.csv 分层汇总。上线和离线的证书不要混用。
- GitHub 保存代码、报告、正式逐题输出、冻结信息和可重建数据。离线 ZIP 另含原始输入、开发中间文件和实际二进制。git 分支不提交大输入和二进制。执行 python3 phase14/regenerate.py 可按密钥重建全部本轮输入并验证 SHA256，已有文件只验不覆盖。CPU 相关二进制若不能运行请在本地重编。
- 复现请使用副本。不要再次在原冻结目录运行 freeze_run.sh。它是初次独立实验的流水线记录，会拒绝覆盖原冻结。bench 的原版验证会核对工作目录及 CPU 列表，迁移需先运行 replay_relocate.py。保持对应的两个或四个 CPU，在相同 taskset 掩码下执行其输出的复测命令。密钥已公开，复测不能再作为新盲测。更换 GCC 或目标指令集可能改变二进制哈希，允许差异时需保留新清单。

    python3 phase14/regenerate.py
    bash phase14/benchmark/replay_build.sh
    g++ -O3 -std=c++17 -march=native phase14/AstraTide.cpp -o phase14/bin/tide
    g++ -O3 -std=c++17 -march=native phase14/fused.cpp -o phase14/bin/fused
    taskset -c 6,7 python3 phase14/benchmark/replay_relocate.py --dest /tmp/replay-a --allow-rebuilt-binaries
    taskset -c 0,1,4,5 python3 phase14/tide/replay_relocate.py --dest /tmp/replay-b --allow-rebuilt-binaries
    taskset -c 0,1,4,5 python3 phase14/fusion/replay_relocate.py --dest /tmp/replay-c --allow-rebuilt-binaries

## 独立算法和复核

    g++ -O3 -std=c++17 phase14/AstraPrice.cpp -o phase14/bin/price
    g++ -O3 -std=c++17 phase14/AstraLast.cpp -o phase14/bin/last
    python3 phase14/price_verify.py
    python3 phase14/last_verify.py
    phase14/bin/price 3.8 < phase14/benchmark/blind/inputs/C14-08.in > /tmp/witness.out
    python3 phase14/benchmark/audit_price_independent.py phase14/benchmark/blind/inputs/C14-08.in /tmp/witness.out --H 49999997 --out /tmp/check.json
    python3 phase14/support/verify.py
    python3 phase14/support/supported_ceiling.py

- price_math.md、support/audit.md 是核心定理及 500 任务非支持最优反例。support/instrument.py 只在 bin 下编译插桩研究核，support/*.log 为已存三次真实诊断。price_extra 另有两道跨符号证明。
- rolling_theory.md、rolling_price.md、group_review_last.md、price_review.md 和 tide_review.md 解释几何、限制和独立审查。warm_literature.md、benchmark/literature.md 记录算法组合与评测论文。
- consensus_math.md、group_index.md、bound_pdb_theory.md、dssr_research.md、wide_next.md 覆盖其余方向。所有开发和揭示后案例不得参与正式盲测的分数汇总。

## 七路扩展与最终汇总

优先使用 [三批逐题表](fast/all_cases.csv) 和 [最终复核](fast/final_audit.md)。[两链投影上界](fast/pair_check_report.md)、[从投影直接构造](fast/pair_primal.md)、[失败归因](fast/search_attribution.md) 和 [弧共识加强](fast/pair_review.md) 是最新研究。fast 下实验均未回写冻结分数。GitHub 侧保留研究代码、散列、正式逐轮记录及主要证据。包含大文件和开发试验中间输出的完整归档请使用离线包。
