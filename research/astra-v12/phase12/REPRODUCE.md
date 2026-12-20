# Astra V12：独立复现与归档核验手册

本手册使用**解压根目录**（包含 `old/`、`phase12/`）作为工作目录，除显式 `cd` 外均从此处执行。保留原始 A/B freeze 文件、盲集和运行日志，不要覆盖。历史原 baseline 908 完整程序未取得；本轮所有冻结对比仅以四个 V11 分支加仓库 V10 fallback 的 mixed 为基线。既不等同附件九分支 V11，也不是官方 908/918 分。详见 BENCHMARK_README.md 和 FORMAL_RESULTS.md。

## 1. 不运行求解器的完整性审计

```bash
python phase12/archive_integrity.py
```

该脚本仅使用 Python 标准库，迁移目录后仍能核验冻结记录的字节哈希，不依赖原绝对路径。本次运行结果已保存 archive_integrity.log：A/B 分别 12 份锁定源码，8/10 个二进制；冻结快照本地 include 闭包、生成器、harness 哈希全部一致；35 开发、28 历史、37 盲题的题面/生成见证哈希均一致；原 ZIP 九份文件与 old 中原件逐字节一致；三份仓库参考源码的 Git blob SHA-1 一致。正式 A/B 与历史 A 共 408 条运行记录，输出哈希、stdout/stderr 存在性、运行顺序、种子和逐题均分复算均通过，408/408 记录为 OK。37 个事后上界均覆盖其已记录最好合法解。后者仅为静态数值核验，并非重新证明上界或重新计时；若将来归档不含原 ZIP，脚本会明确跳过 ZIP 对照。

数据独立重放（不改输入）：

```bash
python phase12/replay_bench_data.py
```

此前已逐字节复现 100 个 dev/historical/blind 输入和对应生成见证（见 replay_bench_data.log）。盲集真值种子现已公开，因此任何重跑只能称复现实验，不能再次称新盲测。见证目录仅用于校验，永不输入正式求解器。

## 2. 环境和编译

原环境 Linux x86_64，g++ 14.2.0 (Debian 14.2.0-19)，Python 3.12.16，glibc 2.41；实际计时 CPU 0–3，四 worker 分别绑定一个逻辑核，程序自身串行；外时限 4.30 s，内部目标 4.12 s，RLIMIT_AS=256 MiB。编译依赖标准 GNU/Linux C++ 库；mixed 旧 V10 及 M04 完整参考是 C++20，其他新原型 C++17。原机使用 -march=native，不保证其他架构或编译器生成同样字节、相同运行速度。

建议从**归档副本**复现。以下命令不覆盖 A/B 冻结二进制，mixed 编译会覆盖副本的 bin/{flat,free,lattice,tight,v10repo,classify,scorer,m04}：

```bash
bash phase12/build_baselines.sh
mkdir -p phase12/bin
(cd phase12/frozenA && g++ -std=c++17 -O3 -march=native phase12/AstraPrimal.cpp -o ../bin/primal_A_rebuilt)
(cd phase12/frozenB && g++ -std=c++17 -O3 -march=native phase12/AstraParetoAnytime.cpp -o ../bin/pareto_anytime_B_rebuilt)
(cd phase12/frozenB && g++ -std=c++17 -O3 -march=native phase12/stage_wrapper_hybrid.cpp -o ../bin/stage_wrapper_hybrid_B_rebuilt)
# v2 冻结文件名不同于当时编译文件名；保留临时相对路径以重建字节一致的二进制。
repo_root="$PWD"
tmp="$(mktemp -d)"
mkdir -p "$tmp/phase12"
cp phase12/frozenB/phase12/AstraBlockDP_v2.cpp "$tmp/phase12/AstraBlockDP.cpp"
(cd "$tmp" && g++ -std=c++17 -O3 -march=native phase12/AstraBlockDP.cpp -o "$repo_root/phase12/bin/blockdp2_B_rebuilt")
rm -rf "$tmp"
sha256sum phase12/bin/*_frozen phase12/bin/*_rebuilt
```

本轮之前已从冻结快照重编上述四程序，原路径/编译文件名正确时 SHA256 与冻结二进制全数相同（frozen_rebuild_hashes.log）；若直接编译 AstraBlockDP_v2.cpp，因 __FILE__ 等编译路径内容差异，原机生成哈希不同，但不代表逻辑必有差异。以实际哈希核验为准。打包后如 zip 提取器未恢复执行权限，可对 **bin 中可执行文件** chmod +x。禁止修改归档 old 文件。

冻结 A 仅编译一个 C++17 源入口；本地 include 链与同级 old/AstraJoint.cpp 均已封存。冻结 B 的 wrapper、分类、分支与末阶段是多个二进制，wrapper 自己的目录必须同 baseline 各二进制目录一致；它依赖 Linux /proc/self/exe、fork、exec、临时文件。这是研究组合原型，不是可直接提交的单文件。欲在单个提交程序中实现该策略，须内嵌各分支并重新验证实际时间预算，不应声称冻结 B 已是可提交版。

独立运行示例（从归档根目录）：

```bash
phase12/bin/primal_A_frozen auto 4.12 15076213 4 < phase12/dev/inputs/D1-01.in > /tmp/A.out
phase12/bin/scorer phase12/dev/inputs/D1-01.in /tmp/A.out
phase12/bin/stage_wrapper_hybrid_B_frozen auto 4.12 15076213 tight-blockdp ./phase12/bin/pareto_anytime_B_frozen ./phase12/bin/blockdp2_B_frozen 3.25 < phase12/dev/inputs/D1-01.in > /tmp/B.out
phase12/bin/scorer phase12/dev/inputs/D1-01.in /tmp/B.out
```

ParetoAnytime 独立 CLI 是 `envelope LIMIT MAXLABELS MAXSTATES`，后两参数**不是程序种子**；冻结 B 采用 550000/200000，n<=22。BlockDP2 CLI `auto LIMIT SEED [warm-path|-] [0]`；warm-path 用于本次运行现场生成的合法路径，归档路径仅可用作明确标识的离线邻域诊断。当前 AstraPrimal.cpp / AstraBlockDP.cpp 可能是继续研究版，不可拿其替换 frozenA/B，再冒称为原冻结结果。

## 3. 复跑既有冻结 A/B（非新盲测）

原 freeze JSON 保存的是原机器**绝对**路径，B 的子执行文件参数另为相对根目录的 `./phase12/bin/...`。BENCHMARK_README.md 中某些示例假定 cwd=phase12，此处特别规定正式实际重放从归档根目录运行。不要直接从 phase12 内按原 B freeze 执行；否则子进程路径错误。

如果当前机器能执行原二进制且所有哈希相同，先运行第1节审计，再仅生成新目录中的重定位配置：

```bash
python - <<'PY'
from pathlib import Path
import json, shutil
root=Path.cwd().resolve(); assert (root/'phase12').is_dir()
p=root/'phase12'; old=Path('/workspace/scratch/ccb9fc102510')
d=p/'replay_blind'; assert not d.exists()
shutil.copytree(p/'blind',d)
bundle=[]
for x in 'AB':
    f=json.loads((p/f'freeze_{x}.json').read_text())
    for k in ('binaries','sources'):
        f[k]={str(root/Path(a).relative_to(old)):v for a,v in f[k].items()}
    # B 的两个相对子程序路径保持不变（本手册从 archive ROOT 执行）。
    cmd=f['solvers']['candidate']['command']
    cmd[0]=str(root/Path(cmd[0]).relative_to(old))
    (d/f'freeze_{x}_relocated.json').write_text(json.dumps(f,indent=2)+'\n')
    bundle.append(f)
(d/'freezes.json').write_text(json.dumps(bundle,indent=2)+'\n')
print('Post-reveal replay only; original blind/freeze records preserved.')
PY
python phase12/benchmark.py bench --data phase12/replay_blind --dest phase12/replay_A --freeze phase12/replay_blind/freeze_A_relocated.json --workers 4 --internal 4.12 --external 4.30 --rounds 2
python phase12/benchmark.py bench --data phase12/replay_blind --dest phase12/replay_B --freeze phase12/replay_blind/freeze_B_relocated.json --workers 4 --internal 4.12 --external 4.30 --rounds 2
```

如果编译器/CPU 变了导致源重编二进制哈希变化，不可改写原 freeze 伪装原实验。应在副本中另建“重编后复现”冻结记录，使用 `benchmark.py freeze --dest NEW.json --baseline mixed --candidate '... {limit} {seed} ...' --workers 4 --internal 4.12 --sources ... --extra-binaries ...`；源码和全部子可执行文件清单沿用原 freeze，B 特别需要通过 --extra-binaries 锁定新 BlockDP2 与 ParetoAnytime，新的记录仅放入 replay_blind/freezes.json。也可将 *_rebuilt 改名放到独立复现目录（不要覆盖原始交接归档）。**不再重新生成盲集**，复跑前后记录哈希、环境、全套时间和每题分数，配对两轮、第二轮反序。重复时间受硬件/系统影响，不保证相同分数。不要同时运行任何影响配对核心的其它重计算。

事后精确校验和上下界诊断：

```bash
# 112 题完全穷举，评分器独立审计（计算量较大；已有 small_exact/ 保存）
python phase12/small_exact.py --cases 112 --dest phase12/replay_small_exact
# 上界诊断可基于原 A/B 的实际合法输出，绝不使用生成见证。
g++ -std=c++17 -O3 -march=native old/AstraJoint.cpp -o phase12/bin/joint_bound_replay
python phase12/bound_diagnostics.py --data phase12/blind --results-A phase12/formal_A --results-B phase12/formal_B --dest phase12/replay_bounds --exe phase12/bin/joint_bound_replay --workers 4
```

recorded_primal_ub_audit.py、formal_compare_report.py 等旧脚本部分输出路径固定，若要重算请在整个归档副本运行。正式 A 的 rootUB 是模型诊断的原 stderr，不等同独立认证上界；用 formal_A_root_ub_audit.csv 和 formal_bounds/bounds.csv 分开查看。

## 4. 更近仓库 V47：独立单文件参考基准

在 A/B 冻结之后找到更近的 [experiment/astra-v47 / commit e94b8478b1d92383bffd20d641d307b0020de49a](https://github.com/wasdacfac012/11111/blob/e94b8478b1d92383bffd20d641d307b0020de49a/Astra_V47.cpp)。原样保存 baseline_Astra_V47_reference.cpp，Git blob = 431a806a8dc2c0afa2442f83dbf67f4e8e307cd8，SHA256 = 4919143ed09598e61f92ee688212e65a5159d5c14b50d66c08a4f9b10d0a0f8f。该提交说明 S03 三轮均分907.608231；V47 对仓库自用对照 V10 的提升依赖测法和部分样例，不能等同对附件908.49、官方分数的提升。V47 源已完整归档，原始单文件（仅依赖 bits/stdc++.h）包含 C++20 的 bit_cast、countr_zero、popcount，不能将它说成未经改动的 C++17。它直接读 stdin、写排列至 stdout，默认内部 bA=4.30，固定 RNG 初始值 cM=20261208。静态检查后给出以下**待下一轮实际编译/计时验证**命令，未将 V47 追加到本次冻结或报告任何 V47 新得分：

```bash
g++ -std=c++20 -O2 -pipe phase12/baseline_Astra_V47_reference.cpp -o /tmp/astra_v47_reference
# 只验证接口，此命令不构成4.30s配对测试。
/tmp/astra_v47_reference < phase12/dev/inputs/D1-01.in > /tmp/v47.out
phase12/bin/scorer phase12/dev/inputs/D1-01.in /tmp/v47.out
```

下一轮如用作可公平控制内部秒数/种子的参考，只在**独立派生副本**注入和其他仓库完整基线相同的入口参数；原源码未改：

```bash
python - <<'PY'
from pathlib import Path
p=Path('phase12')
s=(p/'baseline_Astra_V47_reference.cpp').read_text()
a='I main(){using namespace routing;F(!g1())R 0;'
b='I main(int argc,char**argv){using namespace routing;if(argc>2)bA=std::atof(argv[2]);if(argc>3)cM=std::strtoull(argv[3],nullptr,10);F(!g1())R 0;'
assert s.count(a)==1
out=p/'baseline_V47_instrumented.cpp'; assert not out.exists()
out.write_text(s.replace(a,b))
PY
g++ -std=c++20 -O2 -pipe phase12/baseline_V47_instrumented.cpp -o phase12/bin/v47ref
python phase12/benchmark.py bench --data phase12/dev --dest phase12/v47_dev --baseline mixed --candidate './phase12/bin/v47ref auto {limit} {seed}' --workers 4 --internal 4.12 --external 4.30 --rounds 2
```

这是复现参考的时钟/种子最小注入方案，不能直接认定其可用作强于 mixed 的基线（尚无本机对照），也不能等同用户未提供的 main_908。若 V47 较强，则应另建完全独立开发/新盲集并冻结其单文件派生版本；如果最终目标严格 C++17，还需要独立适配、逐项验证 C++20 位操作兼容及复测，原版应保留作只读参考。正式冻结 A/B 的实验结论保持原样。

