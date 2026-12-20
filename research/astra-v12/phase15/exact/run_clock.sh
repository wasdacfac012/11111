set -u
cd "$(dirname "$0")"/../..
r=phase15/exact
ulimit -v 262144
for s in 01 08 11 14 21 24; do 
 for k in 24 40; do
 echo "$s $k"
 timeout 30s "$r"/clock upload15/Primal/formal_historical_S03_macro/R1_S03-${s}_control.out $k 1000000 300 9 12 < phase15/s03/S03-${s}.in || echo "fail: $?"
 done
done
