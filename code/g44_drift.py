"""Shift drift on the visible gas facets of the 4x4 (genus 5) model: settles
the per-point coefficient of the general velocity (NOTES 8.2)."""
import sys
import numpy as np
from scipy.optimize import minimize
import g3_sample as GS
from spatial_avg import bfs_tree, coeffs_for, face_graph

W = np.load('g44_weights.npy'); WU, WV = W[0].tolist(), W[1].tolist()
BOX = {'right': (0.52, 0.69, -0.10, 0.10), 'top': (0.0, 0.18, 0.50, 0.58),
       'bottom': (0.0, 0.18, -0.58, -0.50), 'center': (-0.21, -0.04, -0.10, 0.08)}


def fit1d(vals):
    """Atoms: spacing from data; 1D discrete Gaussian with free scale/shift."""
    v = vals - np.median(vals)
    d = np.diff(np.unique(np.round(v, 6)))
    step = 4.0
    k = np.round(v / step).astype(int)
    u, c = np.unique(k, return_counts=True)
    def nll(p):
        b, e = p
        if b <= 0.02:
            return 1e9
        kk = np.arange(-8, 9)
        w = np.exp(-np.pi * (kk - e) ** 2 / b); w /= w.sum()
        P = dict(zip(kk, w))
        return -sum(cc * np.log(max(P.get(uu, 1e-300), 1e-300)) for uu, cc in zip(u, c))
    best = min((minimize(nll, [b0, e0], method='Nelder-Mead') for b0 in (0.4, 0.8) for e0 in (-0.3, 0.0, 0.3)),
               key=lambda r: r.fun)
    return best.x, dict(zip(u.tolist(), (c / c.sum()).round(4).tolist()))


def run(n, K, seed):
    idx, E, F, steps, adj = face_graph(n)
    root, parent, order = bfs_tree(adj)
    levels, _, EE = GS.build_levels(n, WU, WV)
    nE = len(EE)
    co = {}
    for k, (x0, x1, y0, y1) in BOX.items():
        S = [f for f in order if x0 * n <= f[0] <= x1 * n and y0 * n <= f[1] <= y1 * n]
        co[k] = (len(S),) + coeffs_for(S, parent, order, nE)
    Z = {k: np.zeros(K) for k in co}
    rng = np.random.default_rng(seed)
    for i in range(K):
        M = GS.sample(n, levels, nE, rng)
        for k, (nS, A, c) in co.items():
            Z[k][i] = (A - 4 * (c @ M)) / nS
    return Z


if __name__ == "__main__":
    K = int(sys.argv[1])
    for n in map(int, sys.argv[2:]):
        Z = run(n, K, 99 + 7 * n)
        np.save(f'g44_Z_n{n}.npy', np.array([Z[k] for k in BOX]))
        print(n, 'saved', flush=True)
