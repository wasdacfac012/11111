# Astra V12 (研究工程，不是完整竞赛提交)
本目录为用户 V11 研究交接的独立后继。所有新算法保存在本目录，旧 ZIP 解开在同级 old/，未改旧源。请先阅读最终报告，然后查阅下列技术文件。所有原型原则上单线程，最终冻结 B 包含 POSIX 串行多可执行文件，不能直接作为一个 C++17 比赛提交。

## 关键源码
- AstraPrimal.cpp / primal_model.hpp / rank_primal_model.hpp / conditional_model.hpp：精确增量双指派，rank×mass 定价、条件累计量重建。冻结 A 在 frozenA。
- incremental_assignment.hpp：整数指派灵敏度、动态行条件、双对偶继承；独立 selftest。
- AstraTwoEnd.cpp / AstraTwoEnd_check.cpp：双端固定和惰性分叉；独立小规模条件验证。
- chain_pair_budget.hpp / chain_regret_arc.hpp / chain_triple_budget.hpp：链对账单、链转移遗憾、三链簇下界。
- AstraChainPair.cpp / AstraChainArc.cpp / AstraChainBudget_check.cpp / AstraChainTriple_check.cpp：两代直接链预算构造和诊断。
- AstraDualAudit.cpp：离线根界缺口拆分。
- AstraArcBB.cpp：任意弧分支、块传播、联合槽强制，小规模精确验证。
- AstraParetoExact.cpp / AstraParetoAnytime.cpp / pareto_envelope.hpp：严格非线性仿射标签 DP 和 anytime 证书。
- AstraBlocks.cpp / AstraCuts.cpp / AstraConflict.cpp / AstraBundleCuts.cpp / AstraBudgetProof.cpp：路径块、结构冲突/预算割及切平面。
- AstraFusion.cpp / AstraRecombine.cpp / AstraPartition.cpp / AstraDonor.cpp：全局位置重排、交替环融合、mincut分区树、donor区间重组。
- AstraBlockDP.cpp：块排列与稀疏全局插入；冻结B用 v2 快照。
- stage_wrapper*.cpp：现场串行组合，冻结B在 frozenB。
- 其它带 check/selftest 的源码与脚本是独立验证，不能用其中的 oracle/生成见证作为正式求解输入。

## 编译
Linux, g++ C++17；实际版本与原测试环境见 BENCHMARK_README.md、freeze_A.json、freeze_B.json。
以当前目录为 phase12:
```sh
g++ -std=c++17 -O3 -march=native AstraPrimal.cpp -o bin/primal
./bin/primal auto 4.04 15076213 4 < dev/inputs/D1-01.in
g++ -std=c++17 -O3 -march=native AstraTwoEnd.cpp -o bin/twoend
./bin/twoend 3.95 15076213 8 < dev/inputs/D1-01.in
g++ -std=c++17 -O3 -march=native AstraChainArc.cpp -o bin/chainarc
./bin/chainarc 3.95 15076213 < dev/inputs/D1-03.in
g++ -std=c++17 -O3 -march=native AstraParetoAnytime.cpp -o bin/pareto_anytime
./bin/pareto_anytime envelope 4.04 < small_exact/inputs/E000.in
g++ -std=c++17 -O3 incremental_assignment_selftest.cpp -o bin/assignment_check
./bin/assignment_check
```
所有实例只在 stdin 输入题面，除明确的离线 checker/warm-start 诊断。组合程序只使用**本次**基线现场生成的路径。CLI 的时间为内部秒，正式外限4.30s。

## 结果与证书
- BENCHMARK_README.md：混合基线真实身份、运行环境、生成器、分流和盲测规程。
- attachment_audit.txt：附件175+175行CSV复算与原源码SHA256。
- dev/ (35), historical/ (28恢复I/J), small_exact/ (112), blind/ (冻结后普通+压力)：完整实例及 manifest，生成见证仅供验证；交接记录中S03没有提供原始输入，未据历史散分伪造。
- freeze_A.json, freeze_B.json：冻结的原始绝对路径及哈希。解压到另一目录后，路径需整体重定位；不要修改原始冻结记录，另建复现实验配置，复核哈希。不同CPU/编译器和墙钟环境可能改变限时分数。
- 各 runs.csv/comparison.csv/summary.json/原始out/err 包括失效、超时与实际得分。开发离线诊断与正式盲测分开。
- 各 *_theory.md、*_report.md、literature_*.md 收录完整定理、证明、局限、文献实际链接和失败方向。

## 最后补充（非冻结版本）
- AstraTwoEndMonotone.cpp / twoend_monotone_model.hpp：独立修复连续极小点外舍入使条件值不单调的边界，rounding_regression.in 和 twoend_rounding_check.cpp 实际复现，112题复核见 twoend_monotone_check.csv。旧/冻结源码保留。
- AstraParetoAnytime_single.cpp：单文件 n≤22 C++17精确anytime，make_single_cpp.py 可再生，112原始小题对比整数证书逐项一致。它不支持N500直接求解。
- chain_regret_sym.hpp/.md：前后Bellman对称费用，弧计费分母4，严格新核及35开发根界。
- chain_rank_joint.hpp / AstraChainRankPrimal.cpp：真实秩资源一致性，独立根界与开发原型（非正式晋级）。
- AstraChainExact_single.cpp：完整窄链进度格精确/anytime单文件C++17。./chain_exact 3.65 affine < instance.in；113次单文件复核（112小题及500任务C09），大宽度明确报告不支持。
- rank_transition_cut.hpp / AstraRankCutBound.cpp / AstraRankCutTight.cpp：混合弧/位置变化割、两种开发根界诊断，后者用紧边图精确右导数判断单割能否下降。不是候选求解器。
- AstraSymChainRankPrimal.cpp / chain_sym_rank_joint.hpp：对称遗憾和rank耦合组合原型，8开发题负分，根界更紧。
- REPRODUCE.md 与 archive_integrity.py/log：迁移、冻结哈希、原ZIP原件、408条记录静态复核。
