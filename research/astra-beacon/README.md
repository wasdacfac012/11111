# Astra Beacon：强基线校准和窄链融合

本目录接续[跨带预算组合](../astra-budget-portfolio/README.md)，不修改主分支。先同机同题复测 M04、F15、V14b Tide，再独立验证将 F15 作为热启动、窄链才启用精确结构的单文件 C++17 方案。另有方向可逆的片段检查器，属于独立开发对照。

- [研究报告](REPORT.md)
- [每次运行](results/audited_runs.csv) · [逐题配对](results/paired.csv) · [分组汇总](results/paired_totals.csv)
- [Beacon 源码](src/AstraBeacon.cpp) · [片段测试器](src/signed_moves.cpp)

编译及使用：

    g++ -O3 -std=c++17 src/AstraBeacon.cpp -o beacon
    ./beacon 4.14 15076213 < input.in
    ./beacon 4.14 15076213 sterile < input.in
    g++ -O3 -std=c++17 src/signed_moves.cpp -o signed_moves
    ./signed_moves online_anchor.out .43 15076213 guided 1 < input.in

只有 Beacon 自己是读取标准输入即能完整求解的单文件。片段工具需要已经验证的合法起点，不能使用合成器见证进行正式求解。sterile 使用同一解析器和 F15 适配层，关闭链阶段以测机制影响。

来源：[M04](https://github.com/wasdacfac012/11111/blob/52f885044bb27829b851052b09c2416a88a349aa/jizhun.cpp)、[F15](https://github.com/wasdacfac012/11111/blob/e039f086a5e4558326ff4eb93189a68ea2b7c5cb/AstraL10F15.cpp)、[V14b Tide](https://github.com/wasdacfac012/11111/blob/a17500aefa76e58ff54fb8f8d6cbec8a6bf84a48/research/astra-v12/phase14/AstraTide.cpp)。M04 和原评分器的包装在[上轮归档](../astra-primal/README.md)。F15 的时钟/种子适配用 tests/wrap_f15.py 并按 C++23 编译，Tide 和 Beacon 按 C++17。tests/build_beacon.py 从所钉 Tide/F15 源码可重建 Beacon。

普通组使用归档的 V11 生成器及文件中固定的盐；窄链组由 tests/narrow.py 从已知覆盖生成。链数是上界，算法实际分支只读原题面决定。冻结哈希、逐题输入哈希、随机盐和复现脚本见 results 和 tests，实际输入保存至文件库。
