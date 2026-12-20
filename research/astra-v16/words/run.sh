set -e
for x in stock trie;do
 python3 -B build.py ../../scratch/$x.word.cpp $x
 g++ -DTRACE -O3 -march=native -std=c++17 ../../scratch/$x.word.cpp -o ../../scratch/$x.word &
done
wait
python3 -B evaluate.py
