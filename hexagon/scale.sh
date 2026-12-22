for W in hexw4 hexw2; do for S in "48 54 60" "45 54 60" "46 53 61"; do set -- $S; for m in 1 2 3; do
a=$(($1*m)); b=$(($2*m)); c=$(($3*m)); X=$(( ((b+c)/2-4+1)/3*3 )); Y=$(( ((a+c)/2-4+1)/3*3 ))
timeout 400 python3 fastpmf.py $W $a $b $c $X $Y sc/${W}_${a}_${b}_${c}.log; done; done; done; echo ALLDONE
