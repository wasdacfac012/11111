# V14 冻结快照

基于 research/astra-v13 的 557ae7dc4fad688c68849bbde95e41a1959ef79d。本轮所有求解器、审计程序、实验和报告都在 phase14。主程序和既有实验源码保持原状。

- 正式候选为 warm_portfolio_frozen，依赖和散列见 warm_frozen.sha256，调用由 benchmark/freeze.json 确定。冻结后才生成新的 12 道定向链题和 12 道普通题。输入清单见 benchmark/blind/manifest.csv。两轮同核同评分、次轮反序。每题外限 4.3 秒，失败计零。
- AstraLast.cpp、AstraConsensus.cpp 为独立研究，不进入本次正式候选。前者按最后分歧位置和末链分组做整型证书和候选生成。后者探索二维偏序压缩，所有最优性只在给定受限集合内生效。
- 保留旧路径名 research/astra-v12 是为了延续 V12/V13 源码间的相对引用。这里不是原始 908 程序，不自动提交比赛。
