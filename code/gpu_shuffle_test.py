"""Checks of gpu_shuffle.py: (1) creation probabilities against the explicit descent; (2) complete law for n=2, 3 against enumeration; (3) edge probabilities against the Kasteleyn matrix, n=12, 16;
 (4) long double against double in the periodic descent; (5) independence of the 32 bits of a word."""
import numpy as np, itertools, sys
import gpu_shuffle as gs, g3_sample as GS, genshuffle as G
import warp as wp
@wp.kernel
def kat(o: wp.array(dtype=wp.vec4ui)): o[0] = gs.philox(wp.vec4ui(wp.uint32(0), wp.uint32(0), wp.uint32(0), wp.uint32(0)), wp.uint32(0), wp.uint32(0))
r = np.random.default_rng(3); dev = sys.argv[1] if len(sys.argv) > 1 else 'cpu'
WU, WV = np.exp(.6*r.normal(size=(4, 6))), np.exp(.6*r.normal(size=(4, 6)))
o = wp.zeros(1, dtype=wp.vec4ui, device=dev); wp.launch(kat, 1, [o], device=dev); print("(0) Philox4x32-10 known answer:", " ".join("%08x" % v for v in o.numpy()[0]), "expected 6627e8d5 e169c58d bc57ac4c 9b00dbd8")
def edges(n): return [tuple(sorted(e)) for e in G.edges_of(n)]
key = lambda e: (0 if e[1][0] == e[0][0]+1 else 1, *e[0])
def bits(S, M, E):
    A = M.numpy(); return np.array([[(A[(s,)+S.slot(*key(e))] >> k) & 1 for s in range(S.words) for k in range(32)] for e in E], np.uint8)
n = 9; lev, idx, E = GS.build_levels(n, WU, WV); P = gs.creation_probabilities(n, WU, WV); d = 0
for m in range(1, n+1): d = max(d, max(abs(p-P[m, f[0] % P.shape[1], f[1] % P.shape[2]]) for f, p in zip(GS._faces(m), lev[m][4])))
print("(1) max difference of creation probabilities, n=9: %.1e" % d)
for n in (2, 3):
    E = edges(n); V = sorted(G.verts(n)); w = {e: GS.weight(e, WU, WV) for e in E}; L = {}
    def rec(free, cur, wt):
        if not free: L[tuple(sorted(cur))] = wt; return
        v = min(free)
        for e in E:
            if v in e and e[0] in free and e[1] in free: rec(free-{e[0], e[1]}, cur+[e], wt*w[e])
    rec(frozenset(V), [], 1.); Z = sum(L.values()); S = gs.Sampler(n, WU, WV, 2048, dev, 5); cnt = {}; K = 0
    for _ in range(4):
        B = bits(S, S.sample(), E); K += B.shape[1]; code, c = np.unique(np.packbits(B, 0).T, axis=0, return_counts=True)
        for q, z in zip(code, c): k = tuple(sorted(E[i] for i in np.nonzero(np.unpackbits(q)[:len(E)])[0])); cnt[k] = cnt.get(k, 0)+z
    ex = np.array([L[k]/Z*K for k in L]); ob = np.array([cnt.get(k, 0) for k in L]); chi = ((ob-ex)**2/ex).sum(); print("(2) n=%d: %d matchings, %d samples, unknown configurations %d, chi^2 = %.1f for %d degrees of freedom" % (n, len(L), K, len(set(cnt)-set(L)), chi, len(L)-1))
for n in (12, 16):
    ex = GS.exact_edge_probs(n, WU, WV); E = edges(n); S = gs.Sampler(n, WU, WV, 512, dev, 11); acc = 0; K = 0
    for _ in range(8): B = bits(S, S.sample(), E); acc = acc+B.sum(1).astype(float); K += B.shape[1]
    p = np.array([ex[e] for e in E]); z = (acc/K-p)/np.sqrt(np.maximum(p*(1-p)/K, 1e-14)); ok = p*(1-p)*K > 20; print("(3) n=%d: %d samples, edges tested %d, mean z^2 = %.3f (1), max |z| = %.2f" % (n, K, ok.sum(), (z[ok]**2).mean(), abs(z[ok]).max()))
a, b = (gs.creation_probabilities(3000, WU, WV, t) for t in (np.float64, np.longdouble)); print("(4) n=3000, double against long double: max difference %.1e" % float(abs(a-b).max()))
B = B.reshape(len(E), -1, 32).astype(float); i = [k for k in range(len(E)) if .3 < p[k] < .7][:60]; X = B[i]-p[i][:, None, None]; c = np.einsum('esk,esl->kl', X, X)/(X**2).sum()*32; print("(5) correlation between different bits, max |c| = %.3f, expected size %.3f" % (abs(c-np.diag(np.diag(c))).max(), 3.5/np.sqrt(B.shape[1])/1))
