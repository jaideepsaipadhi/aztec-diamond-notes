"""
Local gas-height law at genus 3: is the single-face law inside each gas facet a
discrete Gaussian governed by the period matrix B, as at genus 1?

Observable: h(f') - h(f) for two faces f, f' of the SAME class (f' - f in the
period lattice 2Z x 4Z) inside the same gas facet.  The discrete component, a
rigid shift of the whole facet, cancels identically, so this is pure local gas
fluctuation -- the genus-3 analogue of the genus-1 self-difference laws.
"""
import sys
import numpy as np
import g3_sample as GS
from g3_facets import detect_oriented
from g3_measure import height_profile, tree_arrays
from spatial_avg import bfs_tree, face_graph


def depth_groups(pp):
    depth = np.zeros(len(pp), dtype=int)
    for i in range(1, len(pp)):
        depth[i] = depth[pp[i]] + 1
    return [np.where(depth == d)[0] for d in range(1, depth.max() + 1)]


def heights(Ms, pe, ps, pp, groups):
    d = np.where(pe >= 0, ps * (1 - 4 * Ms[:, np.maximum(pe, 0)]), 0.0)
    h = np.zeros_like(d)
    for g in groups:
        h[:, g] = h[:, pp[g]] + d[:, g]
    return h


def run(n, K, seed, dmin=4, chunk=200):
    idx, E, F, steps, adj = face_graph(n)
    root, parent, order = bfs_tree(adj)
    pidx, pe, ps, pp = tree_arrays(order, parent)
    levels, _, EE = GS.build_levels(n)
    nE = len(EE)
    Hp = height_profile(n, levels, E, order, pidx, pe, ps, pp, 300, seed - 1)
    facets, sigma, _ = detect_oriented(order, pidx, Hp.var(0), Hp.mean(0))
    groups = depth_groups(pp)
    pairs = []          # (facet, class, i, j)
    for fi, (sel, info) in enumerate(facets):
        S = list(sel)
        P = np.array(S, float); c = P.mean(0); dd = np.abs(P - c).sum(1)
        S = [S[i] for i in np.argsort(dd)[:len(S) // 2]]          # facet core only
        for a in range(len(S)):
            for b in range(a + 1, len(S)):
                dx, dy = S[b][0] - S[a][0], S[b][1] - S[a][1]
                if dx % 2 == 0 and dy % 4 == 0 and abs(dx) + abs(dy) >= dmin:
                    cls = (S[a][0] % 2, S[a][1] % 4)
                    pairs.append((fi, (cls, dx, dy), pidx[S[a]], pidx[S[b]]))
    I = np.array([p[2] for p in pairs]); J = np.array([p[3] for p in pairs])
    keys = sorted(set((p[0], p[1]) for p in pairs))
    kidx = {k: m for m, k in enumerate(keys)}
    lab = np.array([kidx[(p[0], p[1])] for p in pairs])
    counts = np.zeros((len(keys), 9))          # differences -4..4 (units of 4)
    mode_m = {}
    rng = np.random.default_rng(seed)
    done = 0
    while done < K:
        k = min(chunk, K - done)
        Ms = np.array([GS.sample(n, levels, nE, rng) for _ in range(k)], dtype=float)
        h = heights(Ms, pe, ps, pp, groups) * sigma
        D = (h[:, J] - h[:, I]) / 4.0
        Dr = np.round(D).astype(int)
        assert np.abs(D - Dr).max() < 1e-9
        for m in range(len(keys)):
            blk = Dr[:, lab == m]
            if done == 0:
                mode_m[m] = int(np.round(np.median(blk)))
            v = (blk - mode_m[m]).ravel()
            v = v[np.abs(v) <= 4]
            counts[m] += np.bincount(v + 4, minlength=9)
        done += k
    return keys, counts, [len(s) for s, _ in facets], len(pairs)


if __name__ == "__main__":
    n, K = int(sys.argv[1]), int(sys.argv[2])
    keys, counts, sizes, npairs = run(n, K, 777 + n)
    np.save(f'local_g3_n{n}.npy', counts)
    print("facets", sizes, "pairs", npairs)
    import pickle
    pickle.dump((keys, counts), open(f'local_g3_n{n}.pkl', 'wb'))
    agg = {}
    for (fi, (cls, dx, dy)), c in zip(keys, counts):
        agg.setdefault((fi, cls), []).append(c)
    for (fi, cls), cs in sorted(agg.items()):
        c = np.sum(cs, 0); p = c / c.sum()
        print(f"facet {fi} class {cls}: nD={len(cs):3d} N={int(c.sum()):8d}  P(+1)/P0={p[5]/p[4]:.5f}  "
              f"P(-1)/P0={p[3]/p[4]:.5f}  P(2)/P0={p[6]/p[4]:.6f}")
