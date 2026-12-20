# V14 正式独立实验：预冻结协议

## 数据分层与盲性

新种子(commit SHA256) `0f0ce7e1a040f9de59fe77d67b2e0e6e4424cbd0243ba266a0dc715ea792f6dd`，冻结前仅生成承诺，**未生成输入**。完整设计 `generate.py` 固定：12定向链例，每k=2/3/4各4例，含大规模全窗、约30%–50%宽窗、极窄预算、等费用、收益风险正相关；另12普通例由旧模板V1:01,02,03,05,20，V2:03,12,13,22，V3:04,15,23 独立抽样（模板事前指定以覆盖不同结构，不按算法/得分挑选）。不同分层不得混为官方分数估计。

目标程序在冻结前只能使用开发数据。冻结后运行整个套件；后续基于这些结果修改需换独立种子。生成见证仅核验任务合法性，不输入求解器。没有S03官方样本或完整原908源可用，不在结论中冒称。

## 对照与资源

- mixed = 原用户四 V11 独立分支 + 仓库旧V10 fallback；同V12/V13，非原908也非完整V11。
- V13 = phase13/bin/chain_resource_frozen LIMIT affine full，固定版（对定向链12例比较；V13原型低宽度支持，普通组不作不公平对照）。
- V14 = 待agent确认定稿后冻结的候选，必须只从本次输入生成路线，不使用外部见证/预存答案。
- 双轮固定种子 15076213/21845899，程序使用同样可接受种子参数；V13不读取随机种子，具确定性的限时行为仍可能受时钟影响。
- 首轮顺序由案例标签SHA256确定，第二轮严格逆序：链组比较三程序，普通组两程序；每题固定同逻辑核CPU6、7之一，两worker互不重叠使用该核。
- 外部4.30秒墙钟、内部4.12秒；硬RLIMIT_AS 256MiB/进程。候选若用POSIX串行子程序，限额与实际子程序采纳机制必须由其实现单独说明，非可直接提交的单文件。每次计入所有阶段启动与输入输出时间，非法/超时/崩溃/内存失败等计0分。
- 正式跑前其他CPU密集研究应暂停，冻结前决定核集合，不随运行结果改。
- 评分统一原用户仓库 scorer，再整数计费和约束检查与独立指数式复核。每次合法输出汇总时进一步使用60位Decimal审计小数评分。日志有证书时与所有同题合法分数交叉检查，但不声称独立证明其正确。

## 复现步骤

从工作区根目录执行。需先冻结实际候选命令、全部源码及其依赖和子程序二进制（每项 `--source / --binary`）；编译器及参数见候选文档：

```sh
taskset -c 6,7 python phase14/benchmark/harness.py freeze --dest phase14/benchmark/freeze.json --workers 2 \
  --candidate 'CANDIDATE_COMMAND {limit} {seed}' --source SOURCE... --binary EXTRA_BINARY...
taskset -c 6,7 python phase14/benchmark/generate.py blind --dest phase14/benchmark/blind --freeze phase14/benchmark/freeze.json
taskset -c 6,7 python phase14/benchmark/harness.py check-witnesses --data phase14/benchmark/blind
taskset -c 6,7 python phase14/benchmark/harness.py bench --data phase14/benchmark/blind \
  --dest phase14/benchmark/formal --freeze phase14/benchmark/freeze.json --workers 2 --rounds 2
```

冻结清单还锁定输入生成器、上轮基准原代码/二进制、harness及其phase13依赖。冻结源/二进制哈希前后都检查。新环境重跑需如实重新记录机器配置和二进制SHA；盲种子揭露后的重跑不再算独立盲测。

输出目录 `formal/{r1,r2}/CASE.{baseline,v13,candidate}.out/.err`，逐运行 `runs.csv`（含时限、RSS、CPU、程序种子、运行序、原stdout散列、分数、合法性、60位小数审计等），逐题 `comparison.csv`，`summary.json`，`proofs_reported.csv`（如有），`performance_profiles.csv`（固定预算分数相对最佳观测值，失败∞）。正式运行120次。

开发烟测 `dev_harness_smoke{,.log}` 使用已解释的V13 C13-01/10两例，候选=V13自身，用来核验三程序逆序、同核、固定种子、证书交叉检查和精确评分，结果不计为V14盲测。

## 实际冻结（2026-12-20 本轮）

候选 `./phase14/bin/warm_portfolio_frozen auto {limit} {seed}`，SHA256 `cb9873c6ef048d1cd08d34376c5f264259a2fcf94b917a44be45c57c94902c96`。滚动、稀疏、成熟回退均为这次输入现场生成，按严格分数区间保留路线，子进程串行。全部新增 C++17 编译命令 `phase14/warm_build.sh`，冻参完整依赖位于 `phase14/warm_frozen.sha256` 和 `freeze.json`。旧参考 mixed 的仓库旧V10 fallback仍沿用此前原版C++20参考二进制；候选已机械兼容C++17的成熟分支。临时文件+POSIX多可执行适用于研究环境，非直接提交的终版单文件。

实际生成使用 `freeze_run.sh`；`freeze.json` SHA256 `2a63f544b68ee00f429df3fc6340a66a412295a44b4ac436b0b800f6232c57ac`，`blind/manifest.csv` SHA256 `ba2a25201225757206f1cbc601210fd0163e1cc75cffc7ffaa192879e1108b9e`。24/24 生成见证通过，和 phase12/phase13/old 已知manifest比较输入SHA无重复（`blind/disjointness_audit.json`）。新种子在全部候选和依赖锁定后才揭露，保存于 `blind/blind_seed_revealed.txt`。

正式运行前其余agent暂停重任务，经主agent确认后执行：

```bash
taskset -c 6,7 python phase14/benchmark/harness.py bench \
  --data phase14/benchmark/blind --dest phase14/benchmark/formal \
  --freeze phase14/benchmark/freeze.json --workers 2 --rounds 2 > phase14/benchmark/formal.log 2>&1
```

此外用公共非盲开发种子验证全部24题生成路径（仅保留独立验证日志 `dev_generator_check.log`，全部见证合法），不读取正式种子；故障烟测 `dev_failure_smoke` 明确使 /bin/false 非零退出，确认计0分。

## 归档移机复现（非新盲测）

归档需要保留 `replay_required_paths.txt` 列出的完整相对路径（冻结前所有依赖源码/二进制、24题输入/见证及记录）；`old/`、`phase12/`、`phase13/`、`phase14/` 相对位置不变。新机器若兼容原二进制，可直接验证；否则先在**独立解压副本**重编译，绝不能覆盖原正式工作树：

```bash
# 在新解压副本根目录，选择两枚获准CPU；下面6、7仅示例。
taskset -c 6,7 bash phase14/benchmark/replay_build.sh
taskset -c 6,7 python phase14/benchmark/replay_relocate.py \
  --dest phase14/benchmark/replay_new_machine --allow-rebuilt-binaries
# 上一步会输出完整定时复现命令，仍为同一已公开输入，不称盲测。
```

若使用档案中原二进制，不需要 rebuild 或 allow-rebuilt-binaries。脚本匹配所有源码哈希，允许明确记录重编译后的新二进制哈希而不篡改旧冻结；另存原冻结SHA、重定位后机器配置/CPU和所有变化记录。创建新目录，输入通过符号链接指向原归档，不修改原数据。移机后的比较结果可能受CPU、编译器、时钟、启发式扰动影响；原正式数值仅指原环境。

注意：当前 harness 仅用新副本中的 freeze 记录执行相同定时网格，仍会标注其程序化 `formal=true`（协议执行完整）；重定位记录中的 `replay_not_independent_blind=true` 明确区分其为事后复现，无论结果是否一致均不得将其称为新独立盲集。
