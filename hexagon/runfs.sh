#!/bin/bash
# usage: runfs.sh alpha N window
a=$1; N=$2; X=$3; M=$((N+1)); mkdir -p fs_${a}_$N; cp kc_${a}_abs.pkl fs_${a}_$N/W_abs.pkl
for abc in "$N $N $N" "$N $N $M" "$M $N $N"; do set -- $abc
 python3 hexdist9w.py kc_$a.npy $1 $2 $3 243 $X $X > fs_${a}_$N/f_W_$1_$2_$3.log 2>/dev/null; done
touch fs_${a}_$N/done
