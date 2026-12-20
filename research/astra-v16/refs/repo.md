# 研究仓库去重记录

## 2026-12-20 16:54 UTC 首查

GitHub 接口列出全部 9 个分支，再按分支读取头提交。下表反映查询时点，结论取自对应版本的研究档案。下列历史试验未在本轮重跑。

| 分支 | 提交 | 当时提交说明 |
|---|---|---|
| experiment/astra-f14b | [65ef2c1a01d5d6ead86485e6aef333daebc4b962](https://github.com/wasdacfac012/11111/commit/65ef2c1a01d5d6ead86485e6aef333daebc4b962) | 在相同 S02 输入上交错复测 F13、F14、F14B 和 M04，存档 300 份合法输出 |
| experiment/astra-v10 | [21953246a2124b68b1e29331d2c795c530242eec](https://github.com/wasdacfac012/11111/commit/21953246a2124b68b1e29331d2c795c530242eec) | 保存 Astra V10 实验版，S03 两轮平均提升 1.003038 分 |
| experiment/astra-v47 | [e94b8478b1d92383bffd20d641d307b0020de49a](https://github.com/wasdacfac012/11111/commit/e94b8478b1d92383bffd20d641d307b0020de49a) | 保存 Astra V47 实验版，S03 三轮均分 907.608231 |
| main | [e039f086a5e4558326ff4eb93189a68ea2b7c5cb](https://github.com/wasdacfac012/11111/commit/e039f086a5e4558326ff4eb93189a68ea2b7c5cb) | 补齐 F13 与 F15 在 T08、X25 和 S03 的三种子对照与复判 |
| research/astra-primal-replication | [a7d2b80850bf9ccd340d6f598ebb645b5df6cf41](https://github.com/wasdacfac012/11111/commit/a7d2b80850bf9ccd340d6f598ebb645b5df6cf41) | Archive Astra Beacon, matched F15/Tide benchmark and signed-fragment tests |
| research/astra-v12 | [f2480e288e954a9f1ee96c2445bf03b722dd3ef9](https://github.com/wasdacfac012/11111/commit/f2480e288e954a9f1ee96c2445bf03b722dd3ef9) | Archive Astra V12 research: verified bounds, exact chain solvers, frozen A/B results (no baseline promotion) |
| research/astra-v13 | [557ae7dc4fad688c68849bbde95e41a1959ef79d](https://github.com/wasdacfac012/11111/commit/557ae7dc4fad688c68849bbde95e41a1959ef79d) | Astra V13: sparse exact resource DAG, rank diffusion and independent narrow-chain blind results |
| research/astra-v14 | [b4fef42f75f83ec150922eebe6bdcc451842c809](https://github.com/wasdacfac012/11111/commit/b4fef42f75f83ec150922eebe6bdcc451842c809) | Add V14 formal paired trials, certificate audits, literature and reproducible research |
| research/astra-v15 | [2421733d48a638fee95cf0036fca4c5ce5e0b5b5](https://github.com/wasdacfac012/11111/commit/2421733d48a638fee95cf0036fca4c5ce5e0b5b5) | Record first independent blind test, adaptive ceilings, and seven parallel research tracks |

### 影响本轮的结果

- [V15 检查点](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/CHECKPOINT.md)及[逐题上界](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/adaptive_bounds.csv)。逐行十进制复加，S03-05、12、18 比 V11 分别收紧 0.032853944466、0.006908355421、0.026593280331，合计 0.066355580218。上界从 917.639359835372 更新为 917.573004255154。CSV 中 V15a 的显示均分为 908.56991926975，两项显示值相减为 9.003084985404。复加只核算表值，未重建原始证书。限这套本地输入。
- [交替环与切面](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/exchange/REPORT.md)。无父后继交换 3、5、7 切口组合及短双环，S03 全卷给额外 0.8 秒后合计 +0.021447481。窗极值与矩形前驱判定、按冲突路径做互斥分支、首条删弧的匹配继承均已试过。按 Smith 计费压缩到 11 块再子集 DP 的无前驱全窗重构相较强解每题低约 0.8 至 1.05 分。重做相同收缩与变深度交换的理由不足。
- [进度格点](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/grid/README.md)、[弧流](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/arc/README.md)、[跨带](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/corridor/REPORT.md)、[后缀补全](https://github.com/wasdacfac012/11111/blob/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/stitch/README.md)。已有两链定价、进度流、惰性分叉、同步带交换及按锚原序完成后缀。最后一种在 25 道成熟 Fused 路线上没有新增收益。仅优化每条链局部最优仍缺乏多链相容的保证。
- [Beacon](https://github.com/wasdacfac012/11111/blob/a7d2b80850bf9ccd340d6f598ebb645b5df6cf41/research/astra-beacon/REPORT.md)。相邻两片段分别反转和互换，12 道普通强起点未改善。V12 的两父后继交替环、V13 的指派切点也已有尝试。可利用现有试验转向有联合约束的多块筛选，避免把重接单独当作新算法。

## 2026-12-20 17:04 UTC

GitHub 分支接口返回 10 项。新增 research/astra-v16，头为 [102813d](https://github.com/wasdacfac012/11111/commit/102813d281fa6e53fc3cf3c6e5bd3b2dce905283)，系本轮已存档的 S03 核对和不相邻片段实验。其他九个分支的头提交均未变化，不重复这一批实验。

## 2026-12-20 17:14 UTC

GitHub 接口复查 10 个分支。唯一变化为本研究分支 [1f88a2a](https://github.com/wasdacfac012/11111/commit/1f88a2a9c6b54f35b4ada9bb0c996359faa79210)，较 17:04 核对时多两次提交。S03 已有 100 次对照、单缺口及多父偏序诊断、价格复核和盲测协议。无需再运行这组 V16a 对照。其余九个分支未发现变化。

## 2026-12-20 17:24 UTC

GitHub 接口返回 10 个分支，除本研究分支外，其余 9 个分支头均无变化。本研究分支现为 [96acdde](https://github.com/wasdacfac012/11111/commit/96acdde477badd71ec1a8d1fdafa42758bce8b2c)。[退款原型](https://github.com/wasdacfac012/11111/blob/96acdde477badd71ec1a8d1fdafa42758bce8b2c/research/astra-v16/refund/README.md)已完成两次增量精确指派损失和前驱价格退还，25 个首叶均合法，但开发集上可用后继骤减和紧预算使首叶质量低于成熟解。新增盲测记录为本次团队已知成果。避免再实现同一首叶算法，改用完整合法路线上的环状恢复。

## 2026-12-20 17:34 UTC

复核 GitHub 10 个分支，仍只有本研究分支变化，现为 [86d680d](https://github.com/wasdacfac012/11111/commit/86d680dc970b4ac048b6e5c86e1dab206c1e3c65)。本轮档案增加三链投影、退款市场和 [V16b 盲测冻结](https://github.com/wasdacfac012/11111/blob/86d680dc970b4ac048b6e5c86e1dab206c1e3c65/research/astra-v16/validation/BLIND_B.md)，仅改动等费和全窗分流。加权逆序偏序试验仍对比已冻结 V16a，避免将无关分流差异算进预算算法。

## 2026-12-20 17:44 UTC

复核 GitHub 10 个分支，唯一变化仍来自本组，现为 [602d39d](https://github.com/wasdacfac012/11111/commit/602d39d6dd638c672a114e44ea9714fccdc15589)。新增 V16b 第二批独立普通组两轮均分 907.47690082390，较 V15a +0.09424144290，两轮方向不同。分支未改动的部分存在计时波动。此次读取再次确认需要单列新分流的实际启用状态，而不能把整批差异全算到新算法。

## 2026-12-20 17:54 UTC

GitHub API 仍返回 10 个分支，本组研究分支更新为 [900cd1e](https://github.com/wasdacfac012/11111/commit/900cd1e9e3c9d0b9763fbe6c5670c2cf91548dab)，另九个分支未变。新增独立 75 题跨分布验证预注册；该组与 ordertrial 的 17 题分开，不能把两者合并成一个同分布考卷。还有凸分配、精确恢复与全局搜索记录。后续保留已冻结对照，不重复这些方向。

## 2026-12-20 18:04 UTC

GitHub API 返回 10 个分支，唯一更新为本组 [48bb73a](https://github.com/wasdacfac012/11111/commit/48bb73a26b1c71dcdc15adff9ef8afe6ad72f966)。最新记录包括 800 次正式运行复核和 V16c 普通组未改善的结论。按 [CHECKPOINT.md](https://github.com/wasdacfac012/11111/blob/48bb73a26b1c71dcdc15adff9ef8afe6ad72f966/research/astra-v16/CHECKPOINT.md) 保持迁移实验、预算网格与正式程序隔离。后续预算判别仅在单独的开发目录内实现，不查看仍在运行的迁移组。

## 2026-12-20 18:14 UTC

GitHub API 返回 10 个分支，唯一更新为本组 [eb453e9](https://github.com/wasdacfac012/11111/commit/eb453e9617f657a1039c7c98fa2a605a87edc24b)。最新提交已保存完整迁移实验复核、总分及预算乘子的上界。V16e 只用已揭示的 19 题做同限时回归，继续单独归档。无其他研究分支更新。

## 2026-12-20 18:24 UTC

核验 GitHub 10 个分支，唯一变化为本组 [7ad9c39](https://github.com/wasdacfac012/11111/commit/7ad9c399608a625b095bdb3d233ce7eeb881eb1b)。提交标题表明已保存 50 题的 V16e 运行、复核和上界。本次核对未读取这些题目的得分或内容。继续把 [新文献的反链修复实验](../pivot/lit_route/README.md) 与上述封存试验隔离。没有其他分支发布相同方法或需合并的新算法。

## 2026-12-20 18:34 UTC

18:34:01 GitHub 分支接口返回 10 支，唯一更新为本组 [99a471c](https://github.com/wasdacfac012/11111/commit/99a471c010c910014903edc52ac8a0f648583647)，上次 7ad9c39。本次只核阅公开研究记录。

- [停止策略](https://github.com/wasdacfac012/11111/blob/99a471c010c910014903edc52ac8a0f648583647/research/astra-v16/pivot/lit_dual/STOPPING.md) 建议实测全程和三个固定切点终局分，再看逐题事后最佳切换的上限。后段继承冠军时必须从各断点实跑。在线调度应胜过开发集选出的最佳固定切点。
- [跨块状态](https://github.com/wasdacfac012/11111/blob/99a471c010c910014903edc52ac8a0f648583647/research/astra-v16/pivot/structure/LEDGER.md) 在 360 微例中，保留一对跨块任务命中受限非线性最优 346 次，零对时 61 次。后段可优先检验跨块前驱并准确计费，再用完整合法解比较切换收益。暂无大规模成绩依据。
- [总报告](https://github.com/wasdacfac012/11111/blob/99a471c010c910014903edc52ac8a0f648583647/research/astra-v16/REPORT.md) 记录 991 对两父弧并集仅一道题胜过所有父路，净增 0.0007462。应让新后段能产生父路之外的新弧。
