#!/bin/bash
for r in $(seq $1 $2); do : > g2b_al_$r.txt; for j in $(seq 0 30); do n=$((96+r+12*j)); a=$((n/3)); b=$((n/6)); ./f1big $n 24 $a $b $((-a)) $((-b)) < g2b_w_$r.txt >> g2b_al_$r.txt; done; done
