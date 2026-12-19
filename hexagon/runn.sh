#!/bin/bash
for kd in "$@"; do set -- $kd; python3 notch.py hexw2.npy 54 54 54 $1 $2 > n_hexw2_k$1_d$2.log 2>/dev/null; done
