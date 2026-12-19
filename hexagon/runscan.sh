#!/bin/bash
for a in "$@"; do for abc in "27 27 27" "27 27 28" "28 27 27"; do set -- $abc; python3 hexdist9w.py kc_$a.npy $1 $2 $3 243 24 24 > sc_${a}_$1_$2_$3.log 2>/dev/null; done; done
