set -eu
mkdir -p archive
for i in 005 008 009 S01 S08 S11 S14 S21 S24 010 013 017 053 063 073; do
case "$i" in
S*) inp=../../scratch/s03/inputs/S03-${i#S}.in;;
*) inp=../../scratch/I/inputs/V$i.in;;
esac
if [ -f "../../scratch/emit$i.txt" ]; then cp "../../scratch/emit$i.txt" "archive/$i.txt"; cp "../../scratch/emit$i.out" "archive/$i.out"; else ../../scratch/emit 3.97 < "$inp" > "archive/$i.out" 2> "archive/$i.txt"; fi
../../scratch/meet "archive/$i.txt" < "$inp" > "archive/$i.meet" 2> "archive/$i.log"
../../scratch/Astra_research/reproduce/local_scorer "$inp" "archive/$i.meet" >"archive/$i.verdict"
echo -n "$i "; tail -1 "archive/$i.log"
done
