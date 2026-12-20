# 开发实验的复现

以当前目录为起点。建议复制一份工作副本，部分脚本会重写对应日志。以下示例在 Linux 单核上执行，需要 GNU C++17、Python 3 和 NumPy。用本机允许的 CPU 编号替换 2。regen 中的生成器、模板、评分器源码与附件相同。I_manifest.csv 是已经揭晓的 I 卷题目哈希，配套输入由项目主体提供。

## 独立程序

每个程序都从标准输入读取一道原题、向标准输出写路线。参数依次为内部时限和随机种子。外部限时和超限判分由另一个脚本处理。示例中的文件只适用于对应子类，完整路由和兜底见项目主线。

```sh
export ASTRA_WORK=/tmp/astra-open
export ASTRA_INPUTS=/path/to/I/inputs
export ASTRA_GENERATOR="$PWD/regen"
export ASTRA_SCORER="$ASTRA_GENERATOR/local_scorer"
mkdir -p "$ASTRA_WORK"
g++ -O3 -std=c++17 regen/local_scorer.cpp -o "$ASTRA_SCORER"
for v in free0 accelerate flat0 flat3 chain0 chain6 chain9 chain10
do
  g++ -std=c++17 -O3 -march=native "$v.cpp" -o "$ASTRA_WORK/$v"
done
"$ASTRA_WORK/accelerate" 4.03 15076213 < "$ASTRA_INPUTS/V005.in" > "$ASTRA_WORK/free.out"
"$ASTRA_SCORER" "$ASTRA_INPUTS/V005.in" "$ASTRA_WORK/free.out"
```

## 两轮开发复查

每题第二轮交换程序顺序。脚本按输出目录名判断测试子类。使用独占单核以避免受其他作业影响。timedchain6.csv 的异常计时见 README。

```sh
taskset -c 2 python3 timed.py rerun-open free0 accelerate > rerun-open.csv
taskset -c 2 python3 timed.py rerun-flat flat0 flat3 > rerun-flat.csv
taskset -c 2 python3 timed.py rerun-chain chain0 chain6 > rerun-chain.csv
```

## 独立开发新题

fresh.py 会重建 fresh/manifest.csv 及同名日志。既有哈希表请先保留副本。固定两轮构造采用宽度 1600、长时限，仅用来分离搜索工作量。

```sh
cp fresh/manifest.csv "$ASTRA_WORK/manifest.csv"
taskset -c 2 python3 -B fresh.py > fresh.csv
cmp "$ASTRA_WORK/manifest.csv" fresh/manifest.csv
taskset -c 2 python3 -B fresh6.py > fresh6.csv
taskset -c 2 python3 -B fresh10.py > fresh10.csv
python3 effects.py > effects.csv
python3 method_table.py > totals.csv
```

## 数学模块的小例复核

verify*.cpp 各自独立测试对应公式和受限图，不要求输入路线。源码定义的精度阈值和取样种子保持不变。完整测试结果见各自日志。

```sh
for src in verify*.cpp
do
  exe="$ASTRA_WORK/${src%.cpp}"
  g++ -O2 -std=c++17 -march=native "$src" -o "$exe"
  "$exe"
done
```

定工作量脚本 pair.py、flats.py、chains.py、second.py 同样接受示例的环境变量。未设时默认使用相对工作目录 ../../scratch。I 卷放在其 I/inputs 子目录，评分器放在其 Astra_research/reproduce 子目录。全窗配对为 pair.py，平费首轮为 flats.py，多链首轮和正反两轮分别为 chains.py 和 second.py。可执行 `python3 chains.py 1600 0 9 10 11 12 13 14 15 16 17` 比较首轮，或执行 `python3 second.py 1600 0 4 5 6 7 8` 比较反向学习与图重放。warm 相关脚本还需要外部已保存的父路线。上述比较均为开发诊断。
