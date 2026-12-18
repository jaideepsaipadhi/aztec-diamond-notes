#!/bin/bash
for n in $(seq $1 12 $2); do q=$((n/4)); ./f1big $n 24 $q $q $((-q)) $((-q)) < w.txt; done
