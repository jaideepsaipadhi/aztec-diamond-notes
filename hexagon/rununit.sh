#!/bin/bash
for abc in "$@"; do set -- $abc; python3 hexdist9.py hexw2.npy $1 $2 $3 243 > u9_$1_$2_$3.log; done
