# 同一位置并行调价，位置之间顺推

原 [bridge.cpp](../bridge/bridge.cpp) 用一张旧边际表同时改所有位置的价格，V001 日志中对偶从 36776.2 回升到 36849.3。改用 [sweep.cpp](sweep.cpp) 的 prices 函数即可。相同位置的全部任务可以同时更新，仍在单线程执行。保持固定 T>0、固定链分解以及固定的行走图。

## 一步实现

初始 occ 各链首任务置 1。保留旧的后向表，按 t 从小到大：

    pᵤ = fᵤ bw[t,u] / Σᵥ fᵥ bw[t,v]
    bᵤ = occᵤ acceptX[t,u]
    hᵤ = 0.5 clamp(log((bᵤ+1e-12)/(pᵤ+1e-12)),−4,4)
    price[t,u] += T hᵤ
    R꜀ = 1 + Σᵤ∈c bᵤ (exp(−hᵤ)−1)
    nextOcc[u] += occᵤ−bᵤ
    nextOcc[nxt[u]] += bᵤ exp(−hᵤ)       若尚有后继
    occᵤ = nextOcc[u] / R_owner[u]
    f'ᵥ = Σᵤ fᵤ node[t,u] exp(hᵤ) a[u,v]，按比例归一

node 是调价前的值。后向表只涉及当前位置与未更新的未来，因而仍有效。occ 是当前模型下链头的后验概率，条件于链头时的接受概率只取决于未改后缀。完成链的概率隐含于 R 中的 1，不能把未完成的链头重新强行归一。一次扫描仍 O(n³) 时间、O(n²) 表，额外 O(n+k) 工作空间。最终照旧调用 prices(false) 刷新后向表及全局 TV。更新轮的 tv 混合了各位置的更新前状态。

## 证明及完全同步的备选

记 Φ=T log Z行走 + TΣ_c log Z链c，行走加价格，链减价格。固定一行时，行走恰选一次，每条链至多选一次。故本步精确变化除以 T 为

    log(Σᵤ pᵤ exp(hᵤ)) + Σ꜀ log R꜀
    ≤ Σᵤ [pᵤ(exp(hᵤ)−1)+bᵤ(exp(−hᵤ)−1)].

使用 log x≤x−1。右边逐项凸，最优 h=0.5 log(b/p)。从 0 朝最优值移动任意比例都安全，平滑和限幅正好沿此方向缩短。若 p≠b 且步长非零则严格下降。不限幅时下降至少 TΣ(√p−√b)²。浮点近似需要重算确认。

若必须全矩阵基于同一旧边际一次并行更新，取

    h[t,u] = clamp(log((b+ε)/(p+ε)),−4,4) / (n+len[owner[u]]).

行走的每条轨迹使用 n 个格，链 c 用 ℓ꜀ 个格。对 exp(Σh) 用 Jensen 上界为 Σ exp(nh)/n，链对应 Σ exp(−ℓ꜀h)/ℓ꜀。再用 log x≤x−1，逐格最优步即上式未截断版本。此法通常过缓，未纳入试跑。

价格梯度是 p−b。存在一条所有因子共同支持的合法路线时，用该路线的能量之和即可给 Φ 下界，故单调值收敛。若消去不影响目标的平移后价格子水平集紧，且每轮扫全行，则由连续性与不一致时严格下降，任意聚点都使所有边际相同。凸性保证为全局对偶最优，若还严格凸则该规范下的价格收敛。支持不匹配时价格可能趋于无穷。对偶收敛不保证排列最优，平滑目标也不是实际得分。

## 轻量回放

七个 I 开发链题，既有 mode=2 历史日志与新扫描各 9 轮、宽 450。新扫描 63 次整轮无对偶回升，最后 TV 在 0.02530 至 0.05625。原评分器核验七题合法。总分 207.6940304473 → 211.8545490907，6 胜 1 负，V054 降 0.2803592365。仍低于 chain_first 的 216.6068674836。历史和本次负载未对齐，仅作机制诊断。[逐题数据](sweep.csv) · [路线及日志](sweep.zip)

    g++ -O2 -std=c++17 sweep.cpp -o sweep
    ./sweep 2 450 < input.in > answer.out
    python3 sweep_test.py ./sweep /workspace/scratch

## 文献

实际用 Crossref、arXiv 联网检索并下载以下后两篇全文。Darroch 与 Ratcliff 的 [Generalized Iterative Scaling for Log-Linear Models](https://doi.org/10.1214/aoms/1177692379) 为经典题录。Berger、Della Pietra、Della Pietra 的 [A Maximum Entropy Approach to Natural Language Processing](https://aclanthology.org/J96-1002.pdf) 第 48–49 页算法 1 与式 16–17，按每个结果的活跃特征总数限制并行步长。von Lindheim 与 Steidl 的 [Generalized Iterative Scaling for Regularized Optimal Transport with Affine Constraints](https://arxiv.org/pdf/2305.07071) 第 3.2 节及定理 3.1，以对偶上包络、仿射约束及分块投影解释 GIS。其归一化假设不可直接替代正负两套路径价格，上述双因子公式及后验递推为针对本项目的独立推导。
