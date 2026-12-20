set -eu
folder=${1:-peel-test}; mkdir -p "$folder"
echo "case,base,new,delta"
for i in 005 008 009 S01 S08 S11 S14 S21 S24 010 013 017 053 063 073; do
case "$i" in
S*) inp=../../scratch/s03/inputs/S03-${i#S}.in;;
*) inp=../../scratch/I/inputs/V$i.in;;
esac
../../scratch/peel ${2:-3.96} < "$inp" > "$folder/$i.out" 2> "$folder/$i.log"
scorer=../../scratch/Astra_research/reproduce/local_scorer
"$scorer" "$inp" "$folder/$i.out" > "$folder/$i.verdict"
base=$("$scorer" "$inp" "eval/$i.base"|awk '/points/{print $2}')
score=$(awk '/points/{print $2}' "$folder/$i.verdict")
delta=$(awk "BEGIN {printf \"%.10f\",$score-$base}")
echo "$i,$base,$score,$delta"
done
