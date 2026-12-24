#!/bin/bash
# Everything that is still missing for the GPU sampler, in one command. Usage: bash gpu_run.sh [device] [quick]
# Writes gpu_results.txt. Default device cuda:0.
cd "$(dirname "$0")"; D=${1:-cuda:0}; Q=$2; O=gpu_results.txt
python3 -c "import warp, numpy, scipy" 2>/dev/null || pip install -q warp-lang numpy scipy || pip install -q --break-system-packages warp-lang numpy scipy
python3 -c "import warp as wp, sys; wp.config.quiet=True; wp.init(); d=wp.get_device('$D'); print('device', d, d.name)" > $O 2>&1 || { echo "device $D not available"; cat $O; exit 1; }
if [ -z "$Q" ]; then
  echo "== checks" >> $O; python3 gpu_shuffle_test.py $D 2>&1 | grep '^(' >> $O
  for n in 200 500 1000 2000; do echo "== speed n=$n" >> $O; python3 gpu_shuffle.py bench --n $n --words 4 --device $D 2>&1 | tail -2 >> $O; done
  echo "== facet law, a=.7, predicted neighbour ratios .13097 and .00225" >> $O
  python3 gpu_shuffle.py facet --n 192 --samples 262144 --words 64 --device $D 2>&1 | tail -4 >> $O
  python3 gpu_shuffle.py facet --n 1000 --samples 16384 --words 16 --device $D 2>&1 | tail -4 >> $O
else
  echo "== quick test" >> $O; python3 gpu_shuffle.py bench --n 48 --words 2 --device $D 2>&1 | tail -2 >> $O; python3 gpu_shuffle.py facet --n 48 --samples 4096 --words 16 --device $D 2>&1 | tail -4 >> $O
fi
cat $O; echo "Results saved in code/$O"
