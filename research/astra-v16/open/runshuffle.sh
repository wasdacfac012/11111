set -eu
root=../../scratch
out=shuffle-dev
mkdir -p "$out"
printf 'case,base,result,delta\n'
for k in 001 006 015 020 025 054 072;do
 inp="$root/I/inputs/V$k.in"
 "$root/shuffle" timedchain/"$k"_*.out chain1600/"$k"?.out <"$inp" >"$out/$k.out" 2>"$out/$k.log"
 "$root/Astra_research/reproduce/local_scorer" "$inp" "$out/$k.out" > "$out/$k.verdict"
 b=$(awk 'NR==1{print $10}' "$out/$k.log")
 a=$(awk '/points:/{print $2}' "$out/$k.verdict")
 awk "BEGIN {printf \"$k,%.10f,%.10f,%.10f\\n\",$b,$a,$a-$b}"
done
