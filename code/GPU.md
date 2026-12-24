# GPU domino shuffling for periodically weighted Aztec diamonds
`gpu_shuffle.py` (NVIDIA Warp; the same kernels run on CPU and GPU). Exact sampler, generalized domino shuffling (Propp; Janvresse-de la Rue-Velenik), any even or odd weight periods.
    pip install warp-lang numpy
    python gpu_shuffle.py bench --n 1000 --words 4
    python gpu_shuffle.py facet --n 192 --samples 65536
    python gpu_shuffle_test.py cuda:0          # all checks, on the GPU
**Design.** One bit per sample, 32 samples per word, `--words` words per call; four words per active face; memory 32 n^2 bytes per 32 samples. The creation probabilities are stored for one period per level.
Random bits: Philox4x32-10, addressed by (face, level, call, word, seed): results do not depend on the device or the order of execution.
**Checked, on CPU only** (gpu_shuffle_test.out, gpu_shuffle_test2.out)
* Philox known answer; creation probabilities equal those of the explicit descent (3e-16); n=3000 in double against long double: 1e-12.
* Complete law for n=2 and 3 with random 4x6-periodic weights, 262144 samples: chi^2 = 7.2 (7 degrees of freedom), 53.8 (63).
* Edge probabilities against the inverse Kasteleyn matrix, n=12, 16. One edge was 4.1 standard deviations off at n=16; with four new seeds (4.2 million samples) it is normal and the largest deviation of 978 edges is 3.4: chance.
* Gas facet, a=.7, spatial average: n=96, 65536 samples: neighbour ratios .13348 +- .00152 and .00217 +- .00019; predicted .13097 and .00225. n=192, 8192 samples: .1306 +- .0043, .0015 +- .0005.
**Not checked: any run on a GPU.** The kernels compile for CUDA (sm75, sm86 binaries were built here), but there was no GPU. Speed on a GPU is therefore unknown.
**Speed on one CPU core:** .79 ms per sample at n=96, 5.3 ms at n=192, 41 ms at n=400 (earlier sampler: 4.9 ms and 39 ms at 96 and 192).
**To finish:** on a machine with an NVIDIA GPU: `bash code/gpu_run.sh` (checks, speed for n = 200 ... 2000, law of the gas facet at n = 192 and 1000; result in code/gpu_results.txt). The script was tested on CPU in its quick mode only.
