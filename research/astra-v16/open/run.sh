set -e
mkdir -p dev
K=${1:-.5}
for i in 005 008 009; do echo -n I$i' '; ./gap ../../scratch/warm/$i.out $K < ../../scratch/I/inputs/V$i.in >dev/$i.out 2>&1 || exit 1; tail -1 dev/$i.out; done
for i in 01 08 11 14 21 24; do echo -n S03$i' '; ./gap ../../scratch/repo/research/astra-v12/phase15/bench/dev/r1/S03-$i.fused.out $K < ../../scratch/s03/inputs/S03-$i.in >dev/S$i.out 2>&1 || exit 1; tail -1 dev/S$i.out; done
