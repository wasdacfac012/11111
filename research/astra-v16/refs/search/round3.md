## 从前驱路径到禁用子路径

17:39 UTC 再次检索中文原句“如何最快解决受限货郎担问题”。Bing 返回内容与题目无关，另两个搜索入口出现限流或验证码。检索日志 query45.log。进一步在 Crossref 按前驱约束旅行商、调度、禁用子路径和时间离散化查题录。完整命令在 narrow.py，返回标题和 DOI 在 narrow.log。其中离散化查询限流，未将其视为文献证据。

- [Mingozzi、Bianco、Ricciardelli，Dynamic Programming Strategies for the Traveling Salesman Problem with Time Window and Precedence Constraints](https://doi.org/10.1287/opre.45.3.365)。根据论文摘要，他们用广义状态空间松弛给动态规划解图定界。适用条件是一个点只访问一次，遵循时间窗和偏序。这里可把完整理想的投影换成几个窗口槽上的剩余访问集合，先在有限维投影上做后向递推。若要保证安全，必须取无遗漏的最优后缀上界。groups 中概率乘积只能排序。若活跃宽度 w，每个位置的未访子集最坏有 2^w 种，每个集合还有末任务和预算标签，不能据此断言精确法可解全部 500 点实例。
- [Villeneuve 与 Desaulniers，The shortest path problem with forbidden paths](https://doi.org/10.1016/j.ejor.2004.01.032) 及 [Di Puglia Pugliese 与 Guerriero，Shortest path problem with forbidden paths: The elementary version](https://doi.org/10.1016/j.ejor.2012.11.010)。本轮核查题录，未取得这两篇全文。对应的两个问题分别要求最短路不含指定连续词，以及额外要求点不重复。可迁移的区别在于禁用所有选定的短环不等于实现全体点恰好一次。对有 n 个时间层、字典前缀状态 P 个的直接自动机，可按每状态每字母推进，O(n²P) 次转移。words 的自主推导只对一组互不包含的简单禁环做稀疏修正，减少稠密推进次数。难点是多种禁词重叠时的漏扣与重复计数，须用跨词前缀统计及伴随量复验。后方两项复杂度均为本项目实现口径。
