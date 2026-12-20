# V13 参考基准与窄链算法：复现及完整性

默认从解压根目录（同级 old、phase12、phase13）操作。V12冻结与盲测数据未改动；本V13正式盲集是新独立12例窄链定向数据，不是普通随机测试总体，不能外推官方918目标。

## 归档文件导航

- V47_README.md：参考来源、C++20/C++17编译和35题开发双轮、15题兼容双轮完整实验。原V47只读源在 phase12/baseline_Astra_V47_reference.cpp，最小派生输入在phase13，机械C++17兼容shim和3,065,604次比较均可独立复核。
- CHAIN_BLIND_PROTOCOL.md：新定向盲测设计、真实配对规程及正式结果；frozenChain内保留候选与V12数学对照的源码依赖。
- freeze_chain_mixed.json、freeze_chain_V12.json：先冻结两个配对，再一次性生成 chain_blind/。
- chain_formal_mixed、chain_formal_V12：每组48次完整记录、原始stdout/stderr、评分及资源。
- chain_formal_comparison.csv、chain_formal_proofs.csv、chain_formal_upper_gaps.csv、chain_formal_summary.json：逐题、声明证书、上界差和汇总；chain_cap_bounds独立旧AstraJoint离线诊断，另行保留，不替换正式结果。
- s03_recovery/：仓库S03重建脚本与原哈希，缺原48MB包，未声称复现S03。

## 静态审计（无需执行求解）

    python phase13/chain_archive_integrity.py

实际PASS：mixed冻结8源/8二进制，V12冻结5源/3二进制；12个盲输入和生成见证哈希、seed commitment、两组96次输出哈希和轮次/种子/评分复算；72条证书区间与所有合法解实际值数值吻合。脚本把原绝对路径映射为当前目录；不重新求解，不是独立证明数学证书正确。原结果见 chain_archive_integrity.log。额外审计生成见证：

    python phase13/benchmark.py check-witnesses --data phase13/chain_blind

见证仅用于核验。不可作为正式solver输入。盲种子已揭示，任何再次生成都只能算已知数据复现，不应称新盲。

## 复编候选与参照程序

原机 Linux x86_64、GCC14.2、Python3.12；相同机器4.30s外部/4.12s内部，256MiB，2 workers绑定6/7。原冻结二进制仍保留，复编另命名，不要覆盖。

    (cd phase13/frozenChain && g++ -O3 -std=c++17 -march=native phase13/AstraChainResource.cpp -o ../bin/chain_resource_rebuilt)
    (cd phase13/frozenChain && g++ -O3 -std=c++17 -march=native phase12/AstraChainExact.cpp -o ../bin/chain_exact_V12_rebuilt)
    g++ -std=c++20 -O2 -pipe phase13/baseline_V47_instrumented.cpp -o phase13/bin/v47ref_rebuilt
    g++ -std=c++17 -O2 -pipe phase13/baseline_V47_cxx17.cpp -o phase13/bin/v47ref17_rebuilt

mixed和评分器由phase12/build_baselines.sh按原分支参数编译（详phase12/REPRODUCE.md），需要时仅在归档副本将classify、flat、free、lattice、tight、v10repo、scorer复制到phase13/bin。冻结AstraChain程序的本地include布局正确，原相对目录封存。此手册未声称在不同CPU/工具链重编二进制哈希必然相同；-march=native、编译路径和时钟搜索可导致字节/分数差异。单文件C++17版候选若由Agent5另提供，以其独立测试记录为准；冻结复现的入口以上include结构为准。

## 复跑正式对照

原freeze中的绝对路径指向原工作区。保留原文件仅移动到新位置而哈希相同的情况，可在当前归档根目录执行以下脚本，生成新的post-reveal复现目录：

    python - <<'PY'
    from pathlib import Path
    import json,shutil
    r=Path.cwd().resolve();p=r/'phase13';o=Path('/workspace/scratch/ccb9fc102510')
    dst=p/'replay_chain_blind';assert not dst.exists();shutil.copytree(p/'chain_blind',dst);b=[]
    for tag in ('mixed','V12'):
      f=json.loads((p/f'freeze_chain_{tag}.json').read_text())
      for k in ('sources','binaries'):f[k]={str(r/Path(x).relative_to(o)):h for x,h in f[k].items()}
      for q in f['solvers'].values():
        if q['command']:q['command'][0]=str(r/Path(q['command'][0]).relative_to(o))
      (dst/f'freeze_chain_{tag}.json').write_text(json.dumps(f,indent=2)+'\n');b.append(f)
    (dst/'freezes.json').write_text(json.dumps(b,indent=2)+'\n')
    PY
    taskset -c 6,7 python phase13/benchmark.py bench --data phase13/replay_chain_blind --dest phase13/replay_chain_mixed --freeze phase13/replay_chain_blind/freeze_chain_mixed.json --workers 2 --internal 4.12 --external 4.30 --rounds 2
    taskset -c 6,7 python phase13/benchmark.py bench --data phase13/replay_chain_blind --dest phase13/replay_chain_V12 --freeze phase13/replay_chain_blind/freeze_chain_V12.json --workers 2 --internal 4.12 --external 4.30 --rounds 2

若机器没有对应CPU号，请在新实验记录中选择等价两个独占CPU；不要冒充旧机计时。若重编产生不同哈希，则在归档副本中按新程序路径/源清单另建freeze，替换仅复现实验目录中的freezes.json，不修改原冻结。保留两轮反序、相同时限评分和失败按0纪律。运行 chain_formal_report.py 会生成或覆盖固定汇总文件；重算请针对归档副本，避免覆盖交接记录。

## 三个未证全局的离线原AstraJoint诊断

实际用 phase12/bin/joint_bound_offline（原AstraJoint.cpp编译版；SHA256 39dcb6e849a6f0a956e1b1b749f4d7058d823f30edd9f712c20d1dbe6edffe37）。固定同题mixed正式运行最高分合法路线为切点，μ=1（整数1e6），若预算剩余占比<2.5%追加μ=14；宽度10、nb24、60轮，旧诊断2.8内部6秒外限。命令：

    taskset -c 6,7 python phase13/chain_cap_bounds.py

该脚本要求chain_cap_bounds输出目录不存在；若重跑请在副本清理旧输出目录或改独立输出路径。三例四次均报告有效证书，均高于所有实际合法分数。与稀疏链原有报告上界取min：
- C13-07: 33.156961522，对mixed gap12.1602824418。
- C13-08: 20.4360109494（仍是稀疏链证书更紧），对mixed gap0.0032493907。
- C13-12: 38.6493175819，对mixed gap7.6868711108。

结合另外9个链全局证书，12例总上界327.5386888713，对mixed/V12/V13的分数差19.8504029434/43.7369742923/26.8188124214。该上界是冻结算法证书与事后双指派证书的最小值组合；不是实测得分，也不属于正式4.30s求解能力。原证书stdout/stderr、锚点哈希、费用、所用μ与差距均在chain_cap_bounds/bounds.csv。

