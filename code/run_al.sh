#!/bin/bash
for r in $(seq $1 $2); do : > al_$r.txt; for j in $(seq 0 30); do n=$((96+r+12*j)); q=$((n/4)); ./f1big $n 24 $q $q $((-q)) $((-q)) < w_al_$r.txt >> al_$r.txt; done; done
