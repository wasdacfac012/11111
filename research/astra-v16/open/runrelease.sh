set -eu
root=../../scratch;out=release-dev
mkdir -p "$out"
printf 'case,base,result,delta\n'
for k in 001 006 015 020 025 054 072;do
 inp="$root/I/inputs/V$k.in"
 "$root/release16" "shuffle-dev/$k.out" <"$inp" >"$out/$k.out" 2>"$out/$k.log"
 "$root/Astra_research/reproduce/local_scorer" "$inp" "$out/$k.out" > "$out/$k.verdict"
 b=$(awk 'NR==2{print $7}' "$out/$k.log")
 a=$(awk '/points:/{print $2}' "$out/$k.verdict")
 awk "BEGIN {printf \"$k,%.10f,%.10f,%.10f\\n\",$b,$a,$a-$b}"
done
