# V13 窄链定向独立盲测协议

**只对窄链输入分布作结论，禁止外推普通全体测试或官方数据。** 本轮接续V12窄链Pareto研究，不修改其冻结与盲测数据。开发数据和正式blind分开；新增数据在两组候选锁定后生成。生成见证仅核验可行性，从不输入求解器。

## 候选和基线

- V13 chain_resource_frozen LIMIT affine full，源码/依赖 frozenChain/phase13/AstraChainResource.cpp、frozenChain/phase12/pareto_envelope.hpp、frozenChain/old/AstraJoint.cpp，采用 g++ -O3 -std=c++17 -march=native。Agent5明确定稿后复制冻结，二进制SHA256 3b0c2c07cf05254639cf6d1e0a786567835b378a9ae23ff1e153e7bcec712bed，源码SHA 7b5d16f525f3c39deb2d7a2e79a73420cdc850ff3a1e7bd01f888b351e170ef0。从输入自行生成初解；失败/超时按零。完整稀疏图不可建完时按冻结代码回退安全算法，不声称在部分图穷搜等于全局最优。
- V12 chain_exact_V12 LIMIT affine，原V12二进制和源码依赖经Agent5确认自开发测试以来未变。binary SHA256 5449afe0f0bf98848ba376b7f6b8bc01c7c60e6403233a7eff1dac8de18d2756。Affine为V12预先开发验证的通用模式，V13沿用相同标签机制。
- mixed：V12确定四个原V11分支+仓库旧V10完整fallback。不是缺失的原908代码。使用字节相同的分类、分支与原评分器二进制复制到phase13/bin。
- 独立V47与mixed的35开发题两轮结果见V47_README.md；V47无显著优势，所以本轮按事先约定采用mixed实用参照及V12数学参照，不根据盲题结果再选择。

两个冻结记录 freeze_chain_mixed.json SHA256 a27f37cedda004a3423dae828516a8f97ad571a1202463589bbdca39b9500652 与 freeze_chain_V12.json SHA256 04d9e2dd86a6ed5ca9c63cf387df9cacd0ebade4aed0363714422f1bb8e9d80f。两者锁定源码、所有可执行、生成器、harness、随机种子承诺、时限、worker和命令；共同候选命令相同，无程序种子参数（候选和V12确定性限时；mixed使用同轮固定种子）。两组锁定之后共用唯一生成的12例。

## 数据设计（冻结前写定）

随机 seed 承诺 e736ac4c94c1c12e03881218c6adf5a6e02445e013e4fcd07be1bf5b36ac1267。在候选确认冻结后才读取秘密seed、生成实例，保存 chain_blind/manifest.csv（SHA256 c3a9b4509b19e80ed576ea0987c57437c32083e68559c5ad08a028663e148ac2）。用同一生成见证计算保守预算，核验各窗/先驱均满足且实际原评分器通过12/12。生成见证不作为求解器输入。

| 任务数 | 链数 | 窗宽类型 | 额外跨链弧 | 紧预算/等价费/相关 |
|---:|---:|---|---:|---|
| 30 | 2 | 较宽 | 0 | 普通 |
| 160 | 2 | 中窗 | 22 | 普通 |
| 500 | 2 | 全窗 | 0 | 普通 |
| 500 | 2 | 极窄 | 400 | 近Smith紧预算 |
| 55 | 3 | 全窗 | 0 | 紧预算、正相关风险收益 |
| 240 | 3 | 中窗 | 144 | 普通 |
| 500 | 3 | 较宽 | 50 | 普通 |
| 500 | 3 | 极窄 | 1000 | 近Smith紧预算 |
| 60 | 4 | 中窗 | 18 | 等价费用、正相关 |
| 180 | 4 | 较宽 | 270 | 正相关 |
| 360 | 4 | 极窄 | 144 | 近Smith紧预算 |
| 500 | 4 | 中窗 | 900 | 等价费用 |

DAG的精确偏序宽度为k：每条链首任务的入度为0，跨链边禁止指向首任务，所以这k点是反链；同时k条原始链覆盖所有任务，因此宽度既≥k又≤k。时间窗可能缩小实际状态数，但不改变原DAG宽度。实际平均窗占比全窗1、宽窗0.46–0.49、中窗0.328–0.334、极窄0.038；最紧Smith费用/预算约0.9996。先选择固定结构组合而非按得分挑选样例，统计结论限于刻意窄链分布。

## 运行方式

Linux，所有其他Agent在正式启动前明确确认CPU重任务结束，仅静态报告工作继续。固定CPU6–7，两个worker，先mixed对照再V12对照，各12×2程序×2轮，共96次。每题每轮配对同核，首轮顺序按输入哈希，第二轮反序；固定轮次种子15076213/21845899，内部4.12s/外部4.30s，硬RLIMIT_AS=256MiB，每个程序自身单线程。候选/V12未接受随机种子则算法确定性（时钟截止可造成不同结果）。所有合法解由同一仓库评分器和独立公式核验。

从工作区根目录，历史记录不可覆盖：

    taskset -c 6,7 python phase13/benchmark.py bench --data phase13/chain_blind --dest phase13/chain_formal_mixed --freeze phase13/freeze_chain_mixed.json --workers 2 --internal 4.12 --external 4.30 --rounds 2
    taskset -c 6,7 python phase13/benchmark.py bench --data phase13/chain_blind --dest phase13/chain_formal_V12 --freeze phase13/freeze_chain_V12.json --workers 2 --internal 4.12 --external 4.30 --rounds 2
    python phase13/chain_formal_report.py

盲种子已在冻结且生成后公开；重跑是post-reveal复现非新盲测。freeze含原绝对路径，迁移方法参考V12 REPRODUCE.md；新编译哈希变化须记录新复现配置。原输出/err、CSV、summary、冻结记录均保留。事后汇总记录求解器声称的proof/global_exact、真实合法得分、score_lo/score_upper、状态和资源指标；独立检查任何报告上界是否低于同题任一合法得分。该检查不能独立证明所有上界/全局最优，需要与原定理代码和穷举验证结合。

## 正式结果

全部96次合法，零超时/非法/内存失败。V13在两项独立配对中均为300.7198764499（12题、两轮均分）。
- 相对V12 283.8017145790，+16.9181618709，5胜7平0负。V12两轮全局证5/12，V13两项配对均9/12。新增全局证题C13-03/04/10/11；C13-08虽未完成也显著改善真值。
- 相对mixed 307.6882859279，−6.9684094780，0胜9平3负。mixed对9个全局证题全部同分，说明旧实用算法在这些窄链题已经达到最优；V13 C13-07/12 memory cap损失2.7030/4.20887，C13-08 time cap损失0.05655。严格证书能力提高不代表实用得分提高。
- V13平均CPU1.152889–1.187523s vs V12 2.244864s；最长墙钟4.130808s、峰RSS102872KiB。mixed为1.741300s/4.113118s/55400KiB。
- 72份V12/V13 proof诊断全部存在，报告上界未低于任何同题合法路径得分，报告自身区间覆盖实际得分，无数值冲突。求解器输出的最小报告上界（各题跨两版及两轮取最小）总和333.9864804374，与mixed/V12/V13的差距分别26.2981945095 / 50.1847658584 / 33.2666039875。这个和是窄链12例的报告上界汇总，不是更强独立数学证书，且未完成两大空间例上界很松。

完整每题、每轮差与证书见 chain_formal_comparison.csv、chain_formal_proofs.csv、chain_formal_upper_gaps.csv、chain_formal_summary.json、原run dirs。数学突破是稀疏状态表示让证书可达范围扩大，实践仍不能直接替代mixed。下一轮可事先冻结通用的资源规模/可行性检测与精确/启发式组合（达到真全局就立刻返回，否则保留当前可行解、剩余时间交给实用搜索），在全新种子验证；不可根据此轮三道失分题挑特定规则后仍称本批为盲测。
