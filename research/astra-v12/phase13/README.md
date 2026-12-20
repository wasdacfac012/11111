# Astra V13：从 V12 否证中继续的独立研究轮次

V12 已封存：GitHub research/astra-v12，commit f2480e288e954a9f1ee96c2445bf03b722dd3ef9。
完整 V12 压缩包保存在文件库。V13 不修改 V12 冻结 A/B、原始附件、仓库原主程序或比赛提交。
本轮重心：
1. 实际稀疏可达状态图 + 预算资源条件后缀DP，扩大窄链精确求解适用范围。
2. 让双指派从退化最优面的联合一致性出发，而非只给一个违反最强的离散匹配加价。
3. 对称链遗憾固定秩的高效全图构造、槽/弧对偶约化损失相互回灌。
4. 局部链对方向min-marginal＋六态冲突因子，而非重叠费用重复计数。
5. 强基准V47复核，C++17兼容移植，仅作为参考，不按微小波动晋级。

以下所有开发数据与V12的盲数据严格区分。最终盲候选是 Agent5 在新窄链盲集生成之前冻结的确定性版本。其他方向均为开发或数学验证，不把上界提升换名为实际得分提升。

## 主要成果索引（已完成）
- AstraChainResource.cpp / AstraChainResource_single.cpp / chain_resource_math.md：完整稀疏预算资源图、条件多乘子后缀界与严格仿射标签，正式独立窄链盲测 +16.918/12题 vs V12精确、−6.968 vs mixed，9/12严格全局。
- CHAIN_BLIND_PROTOCOL.md / chain_formal_comparison.csv / chain_formal_summary.json / chain_formal_proofs.csv：两轮反序96次正式运行及逐题证明，全部合法。
- chain_cap_bounds/：3个未证题原Joint独立上界诊断。
- singleton_rank_report.md / singleton_rank.hpp / singleton_rank_joint.hpp / AstraRankDiffusion.cpp：singleton秩费用扫线核、双向模式slack diffusion，根界改善不等同实际提分。
- TRIANGLE_RESEARCH.md / AstraTriangle.cpp / AstraTriangleTrace.cpp：六态冲突因子与条件账单界；条件弱化要取max旧下界。
- face_joint_theory.md / FaceExactAP.cpp / face_joint.py / face_layered.py：多割联合最优面/分层共同路径。
- parametric_assignment.md / parametric_assignment.hpp：整数精确一维方向优化及多行重价，实验证明方向价格精度不是瓶颈。
- AstraConditionalGraph.cpp / conditional_graph_theory.md：联合条件删边正确但N≥250开发全无新增删边。
- V47_README.md / baseline_V47_cxx17.cpp：完整较新参考的机械C++17移植，不作为晋级或原908文件。
- chain_archive_integrity.py/log：冻结、哈希、计时记录静态审计。
- 详细总体报告在上级 Astra_V13_阶段研究报告.md。
