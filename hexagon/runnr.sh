#!/bin/bash
for abc in "46 53 61" "45 54 60"; do set -- $abc; python3 hexdist9w.py $W.npy $1 $2 $3 243 54 48 > nr_${W}_$1_$2_$3.log 2>/dev/null; done; touch nr_$W.done
