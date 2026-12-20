# S03 复现路径（尚未取得输入）

已从用户仓库只读获取 V47 同一提交 e94b8478b1d92383bffd20d641d307b0020de49a 的 `experiments/jizhun_s03/` 下 6 份复现文件，逐个 Git blob SHA-1 验证通过：
- README.md：efa88c6040e4accc8b4608616fb87d350d48761f
- S03.sha256：bc18c75645f8bdd1c860d315a4ec74ec3f18ae5d
- rebuild.py：65bfd0d4d5faea39637331c508a58903f8dbaae9
- verify_inputs.py：4ecdd2b170ba9b1c7c4eb24eebb9834f053e7462
- fit.csv：9514cd27830230c3b1b97d60fbda87e1264e298e
- screenshot.csv：f8dbbf7ebc5181e082a5da9af031d8a863fd3394

来源：[固定实验目录](https://github.com/wasdacfac012/11111/tree/e94b8478b1d92383bffd20d641d307b0020de49a/experiments/jizhun_s03)。

缺的唯一必要输入资料是原包 [handoff/Astra_L10Fast_full.zip](https://github.com/wasdacfac012/11111/blob/e94b8478b1d92383bffd20d641d307b0020de49a/handoff/Astra_L10Fast_full.zip)（Git tree 确认大小 48,285,668 bytes，blob bdfc8abdc4afffb45a86f1d8f1be2409f23d8139）。当前不下载大包，也不尝试用官方分数拟合测试输入。用户如提供该 ZIP，可直接执行：
```bash
# 从工作区根目录，archive.zip 替换为已获得的原包路径。
python phase13/s03_recovery/rebuild.py archive.zip phase13/s03_rebuilt
python phase13/s03_recovery/verify_inputs.py archive.zip phase13/s03_rebuilt
```
脚本先核对包内 inputs.sha256 及 local_scorer.cpp 的固定哈希，再按原25组 S02 输入分别对非对角风险值平移/截断；仅第20题不同，原收益按0.930679缩放后千分位取整。最后必须匹配已锁定的全部25个 S03 哈希。无原 ZIP 或逐例哈希吻合的 S02 输入，就不能声称已复现 S03。即使成功，也只用于已知模拟数据的历史对照，不用作本轮正式盲集，不以其上界外推官方。
