# V15 复核与试验入口

运行目录为含 phase12、phase13、phase14、phase15 的工作根。调度和评分继承 phase13/benchmark.py。正式数据与探索数据分开。

## 冻结与验收

- 预注册见 PROTOCOL.md。盲种 SHA256 在 commitment.json。未揭示的 .private/ 仅在执行环境留存，切勿提交或发布。盲套件只允许一次。单独 S03 默认读取 phase15/s03/S03-01.in … S03-25.in，25个 SHA 与两份历史记录相同。
- 默认基准为 phase14/bin/fused，原评分器 phase13/bin/scorer。采用 V14c 冻结的现有二进制，允许在副本重编，新旧哈希差异必须记录。另有完整程序时可用 --baseline 'path {limit} {seed}' 代替。所有影响结果的源码应逐个用 --source 标记，额外二进制依赖用 --binary。候选若固定随机种子且不接受参数，应先改为接受相同的两轮种子或另行声明为确定性算法。
- --scope s03 只跑历史验收，--scope blind 单独跑 25 普通+12 压力，--scope both 同冻结覆盖 62 道。run 须与 freeze 使用相同 CPU 掩码。这里不公开盲种，不运行盲测。正式输出在目标目录 formal/ 下保存，summary.json 分列两轮总分和均分。audit 从原始输出重算，不改写结果。复测盲题应另立开发目录。

    taskset -c 6 python3 -B phase15/bench/harness.py verify-s03
    taskset -c 0,1,4,5 python3 -B phase15/bench/harness.py freeze --scope s03 --dest phase15/bench/S01 --candidate 'phase15/bin/candidate {limit} {seed}' --source phase15/candidate.cpp
    taskset -c 0,1,4,5 python3 -B phase15/bench/harness.py run --dest phase15/bench/S01
    python3 -B phase15/bench/harness.py audit --dest phase15/bench/S01

新随机题的即时上界来自逐行和逐列极值与成对 Smith 费用下界。Hamilton 路径除一个尾、一个头外每项都有一个后继与前驱。所有出边收益最大值之和减去其中最小值是总收益上界，入边亦然，取小。风险用所有单点最小风险之和减去其中最大值，取入出两向中的大者为下界。费率与输出量均非负，先后对费取两种顺序的较小者是账单下界。指数参数按有利方向取整，Decimal.exp 用 next_plus 外扩。该界保守，仅作即时通用记录。S03 采用 V11 原已核逐题上界，其十位评分显示与十二位上界可有 5e−11 内显示差。更强的后验界必须另存，不能回填正式成绩。

## 开发

dev_fused.py 产生了 25 个已知 S03 开发见证，CPU6、第 1 轮种子、4.05 秒内限、4.30 秒外限、256 MiB。结果 dev/runs.csv 单轮 908.3633546356，25/25 合法。它不替代两轮正式对照。public-dev 为固定公开种子 D15 普通 25 题、O15 压力 12 题，全部生成见证核验通过，未向求解器提供这些见证。可从根用 dev-data --dest <新目录> 重建。selftest.py 在临时目录用两条故意失败的命令验证 100 次失败全计零及反序，另验超时、超存和 25 个真实基准输出，结果见 selftest.log。

    taskset -c 6 python3 -B phase15/bench/quick.py --dest phase15/bench/explore1 --cases 2,7,10,15,19 --candidate 'phase15/bench/flow_primal {limit} {seed}'
    taskset -c 6 python3 -B phase15/bench/quick.py --dest phase15/bench/explore2 --candidate 'phase15/bench/relay {witness} {limit} 3' --limit 1.60

开发可单核指定子集，也可用 {witness} 注入已有根见证。后一种会标注 extra_time_warm，不能当作同预算总分。quick.py 首次含 {witness} 的试跑遇参数模板异常，在启动任何目标程序前停止。已修正临时占位符传递并核验两组 relay 试验。冻结程序未受影响。
