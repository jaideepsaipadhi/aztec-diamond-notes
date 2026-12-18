#!/bin/bash
for n in $(seq $1 12 $2); do ./f1big $n 24 < w.txt; done
