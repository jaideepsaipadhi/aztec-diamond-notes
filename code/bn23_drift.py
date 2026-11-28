"""BN-generic 2x3 (genus 2) weights, t = 20 of the seed-7 search: facet averages
for consecutive sizes, for testing Theorem 1.2's shift and the colour classes
in a model that satisfies Assumption 2.4."""
import sys
import numpy as np
import g3_sample as GS
from bn_frame import sampler_weights
from spatial_avg import bfs_tree, coeffs_for, face_graph

rng = np.random.default_rng(7); k, l = 2, 3
for t in range(21):
    s = rng.uniform(0.5, 1.0)
    al = np.exp(rng.normal(0, s, (k, l))); be = np.exp(rng.normal(0, s, (k, l))); ga = np.exp(rng.normal(0, s, (k, l)))
np.save('bn23_t20_weights.npy', np.array([al, be, ga]))
WU, WV = sampler_weights(al, be, ga, k, l)
WU, WV = WU.tolist(), WV.tolist()
BOX = {'f1': (0.24, 0.38, 0.17, 0.33), 'f2': (-0.38, -0.24, -0.29, -0.13)}


def run(n, K, seed):
    idx, E, F, steps, adj = face_graph(n)
    root, parent, order = bfs_tree(adj)
    levels, _, EE = GS.build_levels(n, WU, WV)
    nE = len(EE)
    co = {}
    for key, (x0, x1, y0, y1) in BOX.items():
        S = [f for f in order if x0 * n <= f[0] <= x1 * n and y0 * n <= f[1] <= y1 * n]
        co[key] = (len(S),) + coeffs_for(S, parent, order, nE)
    Z = np.zeros((len(co), K))
    r = np.random.default_rng(seed)
    for i in range(K):
        M = GS.sample(n, levels, nE, r)
        for j, (nS, A, c) in enumerate(co.values()):
            Z[j, i] = (A - 4 * (c @ M)) / nS
    return Z, [v[0] for v in co.values()]


if __name__ == "__main__":
    K = int(sys.argv[1])
    for n in map(int, sys.argv[2:]):
        Z, sizes = run(n, K, 500 + n)
        np.save(f'bn23_Z_n{n}.npy', Z)
        print(n, 'facet sizes', sizes, flush=True)
