# Astra：双指派条件化、路径片段运输与独立复验

本目录记录 Codeforces 2291A 的一次研究迭代，**不提供比赛提交稿，不宣称达到 918 分**。完整方法在 [研究报告](REPORT.md)，论文迁移见 [检索笔记](LITERATURE.md)，实际对照在 [总表](results/summary.csv)、[逐题两轮成绩](results/comparison.csv) 和 [逐运行核验](results/runs_audited.csv)。

本轮以 V11 交接包恢复历史数据，并接在 [Astra V12 归档](../astra-v12/README.md) 后做交叉复验。直接前缀双指派和小规模片段 DP 有明确先例；本轮是同一 M04 基线下的独立复验，不把这些探索冒称首次提出。新增的等长片段运输、触碰式费用上模型和末端精确比分修复，单独标注实验范围。

## 文件与复现

- `src/astra_joint_prefix.cpp`：冻结双指派前缀构造／分支定界实验，C++17。
- `src/astra_primal.cpp`：冻结双指派低约化损失引导的非连续秩重排，C++17。
- `src/astra_macro.cpp`：冻结耦合切口、整路线片段子集 DP，C++17。
- `src/astra_gap.cpp`, `src/astra_blockgap.cpp`, `src/astra_gap.hpp`：非邻接单点与同长片段运输，开发对照，非主盲测。
- `src/astra_joint_cert.cpp`, `src/exact_score_compare.hpp`：独立的末端精确比分修复，**未替换任何正式记录中的冻结程序**。
- `tests/`：穷举、Pareto/预算核验、测例与边界反例。
- `results/`：输入哈希、每次成绩、上界差距、冻结协议、随机盐。完整合成输入与阶段性见证随私有文件库归档；仓库不提交巨型二进制包或运行可执行文件。

在本目录运行 `bash build.sh`。独立原型使用 GNU C++17；M04 原版含 C++20 以上原语，等时对照用 C++23 的独立 clock/seed 包装，源文件不被编辑。编译版本不复现历史机器的随机轨迹。例：

```sh
./bin/prefix none 3 bnb 0 0 1 1 < tests/unsupported4.in
python3 tests/small_verify.py bin/prefix --audit --count 120
python3 tests/pareto_prefix_boundary.py "$PWD/bin/prefix" --source src/astra_joint_prefix.cpp
python3 tests/pareto_prefix_boundary.py "$PWD/bin/prefix_cert"
python3 tests/benchmark.py /path/to/blind/inputs /path/to/new_run --bin bin --workers 4 --rounds 2 --mode prefix --warm 3.05 --fit 4
```

生成盲样为 `python3 tests/make_cases.py blind new_folder --generator ../astra-v12/old/Astra_V11_samples.py --seed "$(cat results/blind_seed.txt)"`。运行者应先核对输入哈希；历史 S03 由仓库既有的 `experiments/jizhun_s03/rebuild.py` 和 `handoff/Astra_L10Fast_full.zip` 复原。正式原型不接触生成器见证，也不使用输入指纹。Codeforces 的 [题面及原评分定义](https://codeforces.com/contest/2291/problem/A) 优先，本文实测采用指定的 4.30 秒而非放宽到题面 5 秒。
