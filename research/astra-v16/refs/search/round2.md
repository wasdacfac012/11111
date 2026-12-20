## 第二轮检索与换线

UTC 17:24。在搜索引擎按用户指定中文原句检索，原始响应标记见 query30.log。Bing 成功响应但此处的标题与组合优化无关，Google 限流、百度需要验证。另以时间窗、前驱调度与加权完成时间、状态空间松弛、随机指派等英文主题查询 Crossref，见 numeric.py 及 numeric.log。有两组查询限流，仅用实际检索到的文献。路由组另有检索记录。

- [C. N. Potts (1985), A Lagrangean Based Branch and Bound Algorithm for Single Machine Sequencing with Precedence Constraints to Minimize Total Weighted Completion Time](https://doi.org/10.1287/mnsc.31.10.1300)。Crossref 摘要说明依次加入约束的乘子，在保持系数非负下推动下界，从零代价变量取可行序，并用移除和替换约束加强界。适用于单机前驱总加权完成时间。这里的转移费用另有相邻奖惩，要在任务先后定价之外加弧指派。当前投影账单可结合删除后继承，稀疏前驱下每条路 O(n³)，全面分支最坏仍指数。最大障碍是预算与收益非线性不能由一个零约化费用解直接决定。未引用文章未核实的运行时间。
- [G. Righini, M. Salani (2009), Decremental state space relaxation strategies and initialization heuristics for solving the Orienteering Problem with Time Windows with dynamic programming](https://doi.org/10.1016/j.cor.2008.01.003)。数据库检索到书目信息。迁移的是逐步恢复被放松的访问关联这一类方法。对可跳点带窗路线，可先放弃一部分访问历史，发现非法重复时再增广。此题要精确访问全部任务，可以把互相冲突的两两链投影联合成三链，减少同时放松的关系。三链动态规划状态乘积为各链长度加一之积，完整恢复全部投影会回到最坏指数的联合格点。三链并未消除其他链和硬预算的不相容。
