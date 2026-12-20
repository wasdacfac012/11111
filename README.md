1111111

## 从上传的 F13 继续

[当前保留版 AstraL10F15.cpp](AstraL10F15.cpp) · [F15 说明、逐点分差和 750 次复判](experiments/l10_f15/README.md)

F15 比 F14 在 S02 两批三种子均值分别提高 0.917772、0.841759 分。S01、T08 和跨组 X25 分别提高 0.862118、1.616152 和 2.112242 分。四组覆盖 100 个不同的模拟输入，分差分别计算。对照上传的 F13，S02 首批累计提升 1.883597 分。尚未达到稳定提高 5 分的条件，未提交 CF。

### F14

[保留版 AstraL10F14.cpp](AstraL10F14.cpp) · [F13 原件、F14 说明及完整复测](experiments/l10_f14/README.md)

S02 两批各三个种子，F14 比 F13 的均值分别高 0.965825、0.892205 分。S01 均值低 0.067607 分。两版合计 450 次均合法。以上为本地模拟，尚未提交 CF。

## L10 历史交接

**[换号后从这里继续，下一轮 F13](L10_HANDOFF.md)** · [L10 原版](AstraL10.cpp) · [F2 加速版](AstraL10F2.cpp) · [十二轮结果](experiments/l10_followup/L10_All.xlsx?raw=true)

## L10 复测

[完整源码 AstraL10.cpp](AstraL10.cpp) · [复测表](experiments/l10_retest/L10_retest.xlsx?raw=true) · [完整复测包（16.3 MiB）](handoff/Astra_L10_retest.zip?raw=true) · [逐种子得分及复现方法](experiments/l10_retest/README.md)

S01 固定组 25 例、3 个种子，L10 复测均值 891.122786，比同期 N87 高 0.925241 分，比 L14 低 0.054133 分。按 1 分门槛保留 [L14](experiments/l10_retest/l14.cpp)。以上为本地模拟成绩。

## Astra 单文件求解器

**[下载 Astra626_All.zip（293 MB）](experiments/atlas/Astra626_All.zip?raw=true)** · Excel、CSV、源码、350 个模拟输入和历史输出。

[626 版实验总表、逐次得分及 N87 测试数据](experiments/atlas/README.md)

- [按 901.921 回传重新生成的 25 个模拟输入](experiments/feedback901921/inputs.zip) · [生成方法与校验](experiments/feedback901921/README.md)。新组每个输入的任务和矩阵均重新抽样。
- [N87 与 N358 联合校准的 25 例](experiments/feedback358/README.md) · [仅下载 25 个模拟输入](experiments/feedback358/inputs.zip) · [完整包（输入、两版源码、题面和复测脚本）](handoff/Astra_N87_N358_25.zip) · [可重建精简包](handoff/Astra_N87_N358_25_Lite.zip)。这一组的 N87 和 N358 三种子均值分别为 902.724 和 902.843，差值 +0.119。N358 两次线上均值比 N87 低 0.743 分。模拟仍未复现线上排序，本组单独保存，不参与算法晋级。
- [个人固定组保留版本 AstraN358.cpp](AstraN358.cpp) · 三种子均值 904.712831，比 N335 高 1.054454。[独立 25 例复测](experiments/personal/independent/N358/README.md)的均值差为 +1.204784。本次回传的 N358 线上成绩为 C++20 的 902.391 和 C++23 的 901.869，N87 仍以 902.873 领先。
- [N358 完整包](handoff/Astra_N358_Claude.zip) · [N358 精简包](handoff/Astra_N358_Claude_Lite.zip) · [中文题面整理](handoff/CF2291A_ZH.md)
- [N335 上一基线](AstraN335.cpp) · [N303 和 N335 复测包](handoff/Astra_N303_N335_25.zip)
- [原固定组保留版本 AstraN87.cpp](AstraN87.cpp) · N358 在原组的均值为 889.955432，相对 N87 变化 -0.283526。
- [N87 逐点校准组和实测误差](experiments/feedback/README.md) · [三版完整包](handoff/Astra_N87_Feedback_25.zip) · [三版精简包](handoff/Astra_N87_Feedback_25_Lite.zip)。供诊断用，不参与晋级。
- [N303 和 N87 两版复测包](handoff/Astra_N87_N303_25.zip)含两版源码、150 份存档和同一套 25 例的重建脚本。
- [N87 和同一组 25 例的复测包](handoff/README.md)含原版评分器和三种子脚本。可直接下载[完整包](handoff/Astra_N87_25.zip)或[小包](handoff/Astra_N87_25_Lite.zip)。
- [按评测记录拟合的 25 例输入包](experiments/personal/inputs.zip)和[对应的三种子评分、生成方法及分类试验](experiments/personal/README.md)
- [原固定 25 例的历次对照](experiments/standard/README.md)

N358 为 65,469 字节，SHA-256 为 `01805e1dbdb4139445a46247cbfc35f0e40df9ba7d003791b364916644d8b4c4`。N335 为 64,814 字节，SHA-256 为 `0c2d8bd59db9ed9d96c3d2ecdf3f76492a8392f758e443a232d2ce549d9b3427`。N303 为 64,007 字节，SHA-256 为 `5734ad8f8675556270ee17b7c77369da9e863f134fb745e6514c4ffaa826e942`。N87 使用 LF 换行，完整源码为 64,276 字节。Windows 下可用 PowerShell 的 `Get-FileHash .\AstraN87.cpp -Algorithm SHA256` 核对文件。SHA-256 为 `1ae9004e2bbb105bca678fae2f9ed6e8483f62ec989e2c20e20d922e52d9b189`。仓库对提交源码、评分器和输入校验清单固定使用 LF，以免检出时增加长度或改变哈希。

两套输入均为本地模拟，分别计分。要复核新组的所有存档，在 `experiments/personal` 目录下用 Python 3 运行 `python recheck.py`，需要 g++。

[结合两次新回传记录校准的第二组输入和交叉检验](experiments/calibrated/README.md)单独存放，未改变原有两组的评分口径。

[仅更换两例的配对对照](experiments/contrast/README.md)保存了额外的输入补丁、25 例三种子结果和复核脚本。两次回传中 N87 高于 N229，两组新模拟都没有重现这一排序。新模拟只作诊断。

[后继竞争模拟](experiments/dependence/README.md)保持每行收益和风险二元组不变，只调整它们对应的后继。可用 `python3 experiments/seed_check.py` 核对各组 N87 和 N229 的三种子差值。

[组内偏好模拟](experiments/blocks/README.md)在每个后继被选中的次数固定时，检验连接偏向同组任务产生的影响。该组不参与晋级。

[输出量与输入单价模拟](experiments/compatible/README.md)在每个后继被选中的次数固定时，检验高输出量的任务偏好低输入单价的后继这一假设。该组不参与晋级。

只有逐点分数时，可把带有表头的 25 行 CSV 保存在仓库外。运行 `python3 experiments/response.py records.csv N87 N229` 会核对总分并按三组模拟假设分别统计差值。按实际表头替换版本名即可。脚本只在本机读取文件，不会修改评分器或上传记录。
