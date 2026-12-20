set -eu
folder=${1:-multi-dev}; mkdir -p "$folder"
echo 'case,base,score,delta,distinct,tried,done,wins,max_parents,wall'
for i in 005 008 009 S01 S08 S11 S14 S21 S24 010 013 017 053 063 073; do
case "$i" in
S*) inp=../../scratch/s03/inputs/S03-${i#S}.in;;
*) inp=../../scratch/I/inputs/V$i.in;;
esac
../../scratch/multi archive/$i.txt ${2:-1.2} ${3:-1500000} < "$inp" > "$folder/$i.out" 2> "$folder/$i.log"
scorer=../../scratch/Astra_research/reproduce/local_scorer
"$scorer" "$inp" "$folder/$i.out" > "$folder/$i.verdict"
echo -n "$i,"; tail -1 "$folder/$i.log"
done
