# 把跨度证书投影成多组位置指派

依赖同一研究包中 tight 下的 k 弧验证器与原始整数价格。所有证书都离线核验。对增强的根上界计算，不计作可行解或等时得分。

## 关键定理

给真实排列补一个虚点后有 N=n+1 个顶点，后继置换记作 σ。每个起点 i 唯一对应一段含 k 条弧的顺序片段 Wᵢ，其中第 t 个后继为 σᵗ(i)。预设 1≤t≤k<N。由于 σ 为单个 N 环，σᵗ 仍是一一置换且没有固定点。即使 t 与 N 不互素，后两条性质也成立。此时 σᵗ 可以有多个环，所以不能套用单环割。

原跨度证书已经对每个 i 得出下界 mᵢ，并保证该跨度的扣量 Cᵢ(W)≥mᵢ。显式枚举到的片段保存 zᵢ(W)=Cᵢ(W)−mᵢ≥0。未显式枚举的片段保留统一非负下界 bᵢ=lim−2·rad−mᵢ。原因是进入未枚举区需要基础扣量至少为 lim，节点加价非负，两个上下文势的差不低于 −2·rad。此处保留原验证器对枚举范围的检查，包含跨过虚点的情况。

对偏移 t 建立 Dᵢⱼ，取 bᵢ 和所有 W 第 t 个后继为 j 的 zᵢ(W) 的最小值，禁用对角项。真实排列满足

    Σᵢ zᵢ(Wᵢ) ≥ Σᵢ Dᵢ,σᵗ⁽ⁱ⁾ ≥ minAP(D)。

minAP 由整数匈牙利法计算，同时检查所有对偶不等式和已匹配边紧性。给定最优行列势 u,v，Dᵢⱼ≥uᵢ+vⱼ，且 Σu+Σv=minAP(D)。每条已列举片段的剩余下界改为 zᵢ(W)−uᵢ−vⱼ。未枚举的统一剩余下界改为 bᵢ−uᵢ−maxⱼ≠ᵢ vⱼ。因为 bᵢ≥Dᵢⱼ，全部剩余量仍非负。真实路线的扣量中恰好移出了 minAP(D)，因此可以向另一个偏移再次投影。逐轮相加能成立的必要条件是更新两类剩余下界，不能把初始 D 上各偏移的 AP 最优值直接求和。

t=1 时可从当前残差再用同目录 gsd.cpp 的片段互斥和多次过割收费。实现仅将这一额外费用计入当前候选，不把它带到后续投影，避免重复相加。某些模式中该项为零。所有投影的已证下界均可独立竞争，最终取最大。

## 验证和成本

span.cpp 在 tight/check.cpp 的逆向枚举基础上增加跨度记录和指派投影。分别跑每个独立偏移、k 到 1 的递减序列，以及从最强单次偏移开始循环递增。在 tiny 试验中对所有候选界的最大下界与真实排列逐一比较。small_span.py 的输入生成和真值核验取自同包 tight/small.py。开发中一次使用较早训练二进制，独立核验器拒绝了种子 1 的证书。最终采用修正的同包源码重新编译，small.json 记录 120 例、1,386,000 个排列、75,416 个合法排列，53 例严格加强原跨度整数扣量，11 例有正额外互斥扣量，未发现违规。

设显式跨度数为 L，原验证器以外，额外时间 O(k(N³+L)) 加最多三次互斥割分析，额外存储 O(N²+KL)，另有割的位集。CPU 数据取自单次开发运行，表格结尾为进程启动后的累计墙钟秒数，绝非参赛耗时。所有偏移组合都是有效上界，保留全表以供复核。上界计算沿用 tight/common.hpp 的整数指数外包，先将跨度扣量除 k 向下取整，单位为 10⁻¹⁰，再用正切标量换算为分数。此处没有使用启发式求解器输出作为分数。

### 复现

进入本目录。把输入根目录、已解包的 V15 价格目录分别赋给 IN、PR。价格来自 [V15 adaptive](https://github.com/wasdacfac012/11111/tree/2421733d48a638fee95cf0036fca4c5ce5e0b5b5/research/astra-v12/phase15/reconstruct/adaptive)，通过同版本 reconstruct/pack_proofs.py unpack adaptive 解出四个 .nums。新结果写入独立目录，保留已发布证书和原始 CSV。

```bash
set -e
mkdir replayed
g++ -std=c++17 -O3 -march=native ../span.cpp -o replayed/span
g++ -std=c++17 -O3 -march=native ../../../tight/grow.cpp -o replayed/grow
g++ -std=c++17 -O3 -march=native ../../../tight/check.cpp -o replayed/check
python3 ../small_span.py ./replayed/grow ./replayed/check 120 ./replayed/span
for i in 05 12 18 22
do
    ./replayed/span "$PR/S03-$i.nums" "../../../tight/results/$i.cert" < "$IN/S03-$i.in" > "replayed/$i.csv"
    cut -d, -f1-10 "$i.csv" > "replayed/$i.expected"
    cut -d, -f1-10 "replayed/$i.csv" > "replayed/$i.observed"
    diff "replayed/$i.expected" "replayed/$i.observed"
done
cp summary.py replayed/
python3 replayed/summary.py "$IN" "$PR" ../../../tight/results ../../../validation/adaptive_bounds.csv
```
