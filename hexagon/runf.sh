#!/bin/bash
W=$1; shift
for abc in "$@"; do set -- $abc; python3 hexdist9f.py $W.npy $1 $2 $3 243 > f_${W}_$1_$2_$3.log; done
