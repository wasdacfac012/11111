# FAST 开发验证：只读根路径及见证目录

所有路径相对于本仓库根目录，不使用原绝对工作目录。此清单仅供共同开发，**禁止作为正式盲测、禁止从保存路线直接启动在线候选而不计产生路线的成本**。不改变 V14 已冻结的三组测试及其文件。

## 一套可复核的开发清单

| 数据 | 根输入目录 | 原始运行根目录 | 行数 |
|---|---|---|---:|
| 35 常规混合开发，成熟 4.12s 内限 | phase12/dev/inputs | phase12/dev_baseline | 35 |
| 同35题，1.60s/2.00s 内限 | phase12/dev/inputs | phase12/dev_baseline_160, phase12/dev_baseline_200 | 70 |
| 同35题，两轮 V47 与混合 | phase12/dev/inputs | phase13/v47_vs_mixed_dev | 140 |
| 28 历史开发，两轮各两程序 | phase12/historical/inputs | phase12/historical_A | 112 |
| 12 链开发，两轮各三程序 | phase12/chain_exact_bench/inputs | phase12/chain_exact_bench | 72 |
| 18 链开发（6旧+12新），多消融两轮 | phase12/chain_exact_bench/inputs (C*)；phase13/chain_resource_dev/inputs (R*) | phase13/chain_resource_dev | 108 |

合计87个不同输入路径、537个原始执行。均通过了100位十进制重算（原始矩阵以千分单位整数解析，账单整数精确）；每个合法见证的排列、窗、前驱、预算、G/R/账单与原始记录一致。每个输入的SHA均与已有记录匹配，每个具有原始输出SHA的见证也验证一致。链开发的 runs.csv 没有保存输出SHA，此清单新登记，不冒充旧有冻结散列。每行记录包含输入和输出相对路径及 SHA-256、来源 CSV 行号、内限与原运行资源、原评估及新 Decimal 分数，未改变原始记录、未重跑任何算法；重算分数并不等于验证旧时间、内存报告或证明证书。

- `bench_roots.csv`：长表，保持每轮每算法原记录，禁止把 best-of 汇总冒充单次收益。
- `bench_roots.py`：独立只读审计脚本；`python phase14/fast/bench_roots.py --csv /tmp/dev-audit.csv`，不会覆盖已存在的输出。
- `bench_score.py`：公共单见证重算和比对（同输入SHA、指定组/solver/round），例如：

```sh
python phase14/fast/bench_score.py phase12/dev/inputs/D1-01.in phase12/dev_baseline/r1/D1-01.baseline.out
python phase14/fast/bench_score.py phase12/dev/inputs/D1-01.in /tmp/new.out --reference dev_mixed_160
python phase14/fast/bench_score.py phase13/chain_resource_dev/inputs/R00_100_3_normal.in /tmp/new.out --reference chain_v13 --solver full --round 1
```

一切评分都需在 C++ 过程结束后运行。该脚本不负责进程限时或内存限制；正式实验仍执行预冻结外部限时4.30秒、256MiB、同机同并发双轮反序，失败结果零分。

共同成熟总分（35题）：1.60秒 1213.707119761821，2.00秒 1214.931393913717，4.12秒 1217.041695136446。三组来自不同旧运行，故是开发参考而非正式同轮时钟收益；每题参考也可能受随机时钟影响。特别是：相对于存档4.12秒路线做离线提升只能说明局部改进空间，不能宣称达到4.3s算法提分。

## 既有盲测（现已公开，只可作后验）

下列目录不是此次共同开发87题，已有独立复核报告，无须重复跑；若任一路线用于开发新方法，则对该路线永远只能标注后验，不构成新盲测。

- phase13/chain_blind/inputs；phase13/chain_formal_mixed/、phase13/chain_formal_V12/
- phase14/benchmark/blind/inputs；phase14/benchmark/formal/
- phase14/tide/blind/inputs；phase14/tide/formal/
- phase14/fusion/blind/inputs；phase14/fusion/formal/

未来正式对照需在候选/生成器彻底冻结后，用独立种子生成未接触的新输入，并与上述及 phase12/blind 检查SHA不相交。旧路线可用于研究非线性不可支持最优或上界缺口，但再验证必须标明后验。
