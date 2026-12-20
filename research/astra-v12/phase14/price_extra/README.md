# Tide CT-03 / CT-08 独立后验全局最优性复核

本复核在正式冻结测试揭示后执行，仅证实既有 Tide 见证的数学最优性，不能视为新盲测、调整正式成绩或新提分。

CPU5 每例首先运行独立 AstraPrice 冷启动（只读取原始题面，未提供任何已知见证）：

    taskset -c 5 phase14/bin/price 3.65 < phase14/tide/blind/inputs/CT-03.in > phase14/price_extra/CT-03.price.out 2> phase14/price_extra/CT-03.price.err
    taskset -c 5 phase14/bin/price 3.65 < phase14/tide/blind/inputs/CT-08.in > phase14/price_extra/CT-08.price.out 2> phase14/price_extra/CT-08.price.err

两调用均退出0、程序自报complete/exact=1。冷启动真实输出与对应 Tide 正式两轮 stdout 中排列（逐任务忽略空白）完全一致。独立证书直接采用这两条现场冷启动见证以及对应 Price 运行JSON输出的单切点H，未人工选价、拼接或改写排列。无需使用C++生成的图或标签。

## 唯一必要的独立审计代码调整：支持另一符号的切线余量

既有 benchmark/audit_price_independent.py 针对此前C14-08，原本强制 H≥X*>0，因为当 t=(H−X*)/H≥0 时，见证的切线松弛量

    s* = log(H/X*) + (X*−H)/H
       = −log(1−t)−t
       ≤ t²/[2(1−t)].

本次两例冷Price的H均比X*小。因此在本目录复制原脚本为 audit_price_independent_bothsign.py，仅扩展另一个符号的同一严格规则：令 u=(X*−H)/H≥0，

    s* = u − log(1+u)
       = ∫₀ᵘ t/(1+t) dt
       ≤ u²/2.

这个界在u≥0安全，完全有理。原程序取阈值 floor(W*−H B S s*_upper)，切线凹性及所有后续严格有理比较不变。没有将原H替换成X*或重新挑选较易证的价格。最小源码diff见 bothsign.diff；原 benchmark/audit_price_independent.py 不修改。

独立程序不读链覆盖、C++图、价格缓存。用原始直接前驱、原任务位置窗及过期任务必要条件枚举所有可达原任务mask，正反向精确整数最小账单删去不在任何预算合法路径上的边，再针对(H固定)计算每个(mask,last)的精确整数最大后缀W，在原图递归覆盖所有余下前缀。切线不能剪去的真实叶再以有理atanh级数余项证实与见证原非线性分数的顺序。任何未决或更优叶均不发证。

## 结果

|字段|CT-03|CT-08|
|---|---:|---:|
|任务数|450|500|
|现场Price H|49,967,186|49,996,590|
|真实X|49,976,506|50,001,688|
|总账单|7,326,579,908,812|8,488,264,628,509|
|风险毫单位|269,369|250,443|
|原始可达mask|8,635|11,610|
|预算投影保留mask|5,220|11,329|
|含末任务状态|9,989|28,522|
|预算投影删边|6,830|0|
|独立DFS调用|1,688|1,888|
|严格单切面剪枝|828|1,229|
|DFS预算剪枝|0|0|
|完整合法未剪叶|4|2|
|与见证等值叶|1|1|
|严格劣叶|3|1|
|更优叶|0|0|
|未决叶|0|0|
|独立全局最优|是|是|
|独立Python秒|0.517021|0.531864|

每个审计均有30秒的外部timeout保护；两例退出码为0，未触及限时。所证精确最优见证原分数（100位Decimal展示，严格证明本身来自整数/有理比较）：

- CT-03：15.79736959058240272273409379775383454406760570665343571614387015041091066016991987438140106900271395。
- CT-08：14.90066551851987004423097152173906126392001316479926105863277965517892856290152892087650627248927266。

因此该独立原图审计对 Tide 正式两轮中这两个新增严格全局证书给出额外的数学佐证，不依赖Tide同源链进度代码，也未将更好的线性支持路径冒称非线性最优。

## 复现额外审计

    timeout 30s taskset -c 5 python3 phase14/price_extra/audit_price_independent_bothsign.py phase14/tide/blind/inputs/CT-03.in phase14/price_extra/CT-03.price.out --H 49967186 --out phase14/price_extra/CT-03.replay.json
    timeout 30s taskset -c 5 python3 phase14/price_extra/audit_price_independent_bothsign.py phase14/tide/blind/inputs/CT-08.in phase14/price_extra/CT-08.price.out --H 49996590 --out phase14/price_extra/CT-08.replay.json

原始全部JSON、stdout/stderr、退出码、输入和代码SHA256均在本目录。原冻结二进制和所有正式结果保持不变。
