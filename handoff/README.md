# N358 交接包

[完整包](Astra_N358_Claude.zip) · [精简包](Astra_N358_Claude_Lite.zip) · [中文题面整理](CF2291A_ZH.md) · [N358 完整源码](../AstraN358.cpp)

完整包包含个人固定组的 25 个模拟输入。精简包按固定种子重建相同输入。两包均已用 `bash run.sh --check` 核验 25 个输入并重放 75 份输出，N358 三种子均值 904.712831。中文题面按交接材料整理，含[官方原题链接](https://codeforces.com/contest/2291/problem/A)。未提供比赛隐藏数据。

[N358 带中文注释的阅读版](AstraN358_readable.cpp) 恢复了压缩前的 13 个标识符，并补上缩进与说明。已核对 C++ 词法单元并通过 GNU C++23 语法检查。阅读版超过 64 KiB，提交使用 [AstraN358.cpp](../AstraN358.cpp)。

# N335 交接包

[完整包](Astra_N335_Claude.zip) · [精简包](Astra_N335_Claude_Lite.zip) · [中文题面整理](CF2291A_ZH.md) · [N335 完整源码](../AstraN335.cpp)

完整包包含个人固定组的 25 个模拟输入。精简包按固定种子重建相同输入。两包均已用 `bash run.sh --check` 核验 25 个输入并重放 75 份输出，N335 三种子均值 903.658377。中文题面按交接材料整理，含[官方原题链接](https://codeforces.com/contest/2291/problem/A)。未提供比赛隐藏数据。

# N87 逐点校准模拟组

[三版完整包](Astra_N87_Feedback_25.zip) · [三版精简包](Astra_N87_Feedback_25_Lite.zip) · [误差及复测结果](../experiments/feedback/README.md)

这组按 N87 已知分数拟合，供检查模拟数据与线上反馈的一致性。含 N87、N229、N303 三版完整源码、原版评分器及 225 份存档。完整包内有 25 个输入，精简包用 NumPy 重建。两个包都可运行 `bash run.sh --check`。下方原固定组用于版本验收，保持不变。

# N303 与 N87 同组复测

[两版合包，约 114 KB](Astra_N87_N303_25.zip)内含两份完整源码、原版评分器、同一套 25 例的生成器和两版各 75 份存档。可直接将整个 ZIP 传给其他模型。需要 Linux 或 WSL、Python 3、NumPy 和 g++。

- `bash run.sh --check` 可重建 25 例并核验 150 次评分。
- `bash run.sh --both` 可依次重新测试 N87 和 N303。
- `bash run.sh candidate.cpp` 用同组种子比较候选版与个人固定组基线 N303。

下方两个原包只含 N87，与合包的 25 份输入完全相同。

# Astra N87 复测包

下载后将一个 ZIP 直接传给其他模型。私有仓库链接仅对有权限的账号有效。完整包与小包使用同一套 25 例个人固定模拟输入，均不含线上隐藏数据、截图或账号记录。

- [完整包，约 18 MB](Astra_N87_25.zip) 含 25 个原始输入、N87 源码、原版评分器、三种子测试脚本、75 份存档排列和中文说明。
- [小包，约 63 KB](Astra_N87_25_Lite.zip) 用生成脚本和参数替代原始输入。首次运行需要 NumPy。
- [单独查看 N87 源码](../AstraN87.cpp)

解压后进入目录，用 Linux 或 WSL 执行 `bash run.sh --check` 重放存档。用 `bash run.sh` 重测 N87。要对比修改版，将它保存为 candidate.cpp 并执行 `bash run.sh candidate.cpp`。包内 PROMPT.txt 可随文件一起转给其他模型。两个压缩包都不需要仓库访问权限即可在本地运行。

存档总分依次为 901.3163772096、901.5320907142、901.5061143512，三种子均值为 901.4515274250。限时重跑会有波动。
