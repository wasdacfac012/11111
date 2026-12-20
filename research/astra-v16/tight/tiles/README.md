# 短段动态规划加速的长切口证书

这是改做通用构造前的一次离线方法试验。复用上层目录的四份定向价格与 k 弧证明。脚本从同一份源生成正向枚举器与反向核验器。测试样例 S03-05 的 k=40 证书只与已有证书逐题取最小，不应再对其他上界加减其差值。它没有提高可行排列得分。

## 递推

固定阈值 L 与非负进点锚价 a。先对所有出发点枚举长度至多 6 的简单段。只保留真实切口松弛损失加进点锚价低于 C=min(L,1250000+⌊6L/k⌋) 的段。令 Dₕ(i,j) 为同首尾同长度 h 的保留段最小值。F₀(i)=0。若还需 r 条边，从 i 出发的后续损失下界取

    Fᵣ(i) = min(L, max_{1≤h≤min(r,6)} min( min_j [Dₕ(i,j)+Fᵣ₋ₕ(j)], C+min_j Fᵣ₋ₕ(j) )).

每种 h 切法都只放松相邻段的共同成员状态和跨段不重复条件。未单列的首段损失至少 C。对 r 归纳，括号内每个下界均成立，可取最大。枚举部分路径时，其当前损失加末点到终点的 F 若已达 L，整段必不保留。反向计算交换切口左右，并继续把锚价记在原弧的终点。完整枚举仍可指数增长。短段 DFS 的极坏复杂度 O(n⁸)，一次弧延伸需检查 O(n) 个成员。递推耗时 O(6kn²)，表空间 O(6n²+kn)。两个方向共享短段的递推代码，完整长段枚举器方向相反。生成器或核验器遇容量保护均停止报错。

## 保存结果及复算

上层目录执行以下命令。NUM 指向按上层文档从 V15 价格档案解出的 S03-05.nums。INPUT 为同一题输入。核验只需反向程序、输入、价格档与已存的 05.cert。生成器以 k=28 锚价热启动。

```sh
python3 -B tiles/build.py /tmp/astratiles
g++ -std=c++17 -O3 -march=native /tmp/astratiles/long.cpp -o /tmp/astratiles/long
g++ -std=c++17 -O3 -march=native /tmp/astratiles/reverse.cpp -o /tmp/astratiles/reverse
python3 -B small.py /tmp/astratiles/long /tmp/astratiles/reverse 120
/tmp/astratiles/reverse "$NUM" tiles/results/05.cert < "$INPUT"
/tmp/astratiles/long "$NUM" 40 6020000 220 3650000 /tmp/rebuild.cert results/05.cert < "$INPUT"
```

results/small.json 记录另行复测的 120 个随机小图，1386000 个排列，其中 75416 个合法，未发现违反不等式。S03-05 两方向均得到 17715 个低损失段，整数扣减 798231805/40，C++ 安全向上取界为 29.9241654389。用上层 verify.upper 的有理式再向上取 12 位为 29.924165438488。保存日志中训练约 172 秒，反向约 78 秒。此离线计算不满足比赛时限。
