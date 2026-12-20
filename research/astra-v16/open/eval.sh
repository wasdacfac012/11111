set -eu
mkdir -p eval
K=${1:-.09}
echo "case,score_before,score_after,delta,checks,states,records,depth,wall"
for i in 005 008 009 010 013 017 053 063 073 S01 S08 S11 S14 S21 S24; do
case "$i" in
005|008|009) base=../../scratch/warm/$i.out; inp=../../scratch/I/inputs/V$i.in;;
S*) base=../../scratch/repo/research/astra-v12/phase15/bench/dev/r1/S03-${i#S}.fused.out;inp=../../scratch/s03/inputs/S03-${i#S}.in;;
*) base=dev/$i.base;inp=../../scratch/I/inputs/V$i.in;;
esac
cp "$base" eval/$i.base
./gap "$base" $K < "$inp" > eval/$i.out 2> eval/$i.log
../../scratch/Astra_research/reproduce/local_scorer "$inp" "eval/$i.out" > eval/$i.verdict
echo -n "$i,"; tr ' ' ',' < eval/$i.log
done
