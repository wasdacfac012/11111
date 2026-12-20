# 60 分钟节点

17:54:33 UTC 按用户原句“如何最快解决受限货郎担问题”检索。Bing 返回网页但主题漂移，另外三家出现校验或限流。见 query60.log。继续用 Crossref 检索先后约束、有限决策图与完整后缀试算，记录在 rollout.log 和 policy.log。以下两篇分别关联已有工作和下一轮的增量。

- [Bertsekas、Tsitsiklis、Wu，Rollout Algorithms for Combinatorial Optimization](https://doi.org/10.1023/A:1009635226865)。基础策略可从给定前缀生成成品时，用完整成品值指导下一步。保留已知可行补全并逐次验收，就能在该候选序列中避免倒退。每层 k 个动作、n 层、补全成本 T 的直接实现 O(nkT)。在本题重算账单与硬窗，困难在于快速找到能修复多个断口的后缀。仓库 phase15/stitch 的固定相对次序补全已有负结果，本轮不重复。
- [Mingozzi、Bianco、Ricciardelli，Dynamic Programming Strategies for the Traveling Salesman Problem with Time Window and Precedence Constraints](https://doi.org/10.1287/opre.45.3.365)。先后关系、时间窗可压缩可达状态，按层保留满足约束的部分路线。本题把连续时间替换为位置，用剩余集合确定时钟，必须额外保存相邻末项、真实账单和非线性指标。如果理想数为 I，每个理想至多 w 个动作、每末项至多 L 个标签，则直接扩展 O(Iw²L)，还需标签比较开销。I 和 L 最坏仍指数。本题的困难是晚段剩余任务冲突和大规模空间。以上为迁移复杂度。其余题录未以标题推断技术内容。

新路线改为同时保存多种补全的**条件延续值**。截面前指定不可消去的锚任务，允许其他任务有不同到访时机；优先构成多条能往返的后缀，而非固定删除原排列中的已访任务。该方法须以正式时间内可得的真实分验收。
