"""Follow-up to check (3): n=16, four new seeds, 1048576 samples each; exact probabilities as before. Is the 4.1 sigma edge of seed 11 a bias?"""
import numpy as np, sys, warp as wp
import gpu_shuffle as gs, g3_sample as GS, genshuffle as G
r = np.random.default_rng(3); WU, WV = np.exp(.6*r.normal(size=(4, 6))), np.exp(.6*r.normal(size=(4, 6))); n = 16
@wp.kernel
def count(M: wp.array4d(dtype=wp.uint32), out: wp.array3d(dtype=wp.int32)):
    s, c, i, j = wp.tid(); v = M[s, c, i, j]; k = int(0)
    for q in range(32): k += int((v >> wp.uint32(q)) & wp.uint32(1))
    wp.atomic_add(out, c, i, j, k)
E = [tuple(sorted(e)) for e in G.edges_of(n)]; ex = GS.exact_edge_probs(n, WU, WV); p = np.array([ex[e] for e in E]); Z = []
for seed in (11, 101, 102, 103, 104):
    S = gs.Sampler(n, WU, WV, 1024, 'cpu', seed); o = wp.zeros((4, n, n), dtype=wp.int32); K = 0; sl = [S.slot(0 if e[1][0] == e[0][0]+1 else 1, *e[0]) for e in E]
    for _ in range(4 if seed == 11 else 32): wp.launch(count, dim=(1024, 4, n, n), inputs=[S.sample(), o]); K += 32768
    A = o.numpy(); f = np.array([A[q] for q in sl])/K; ok = p*(1-p)*K > 20; z = (f-p)/np.sqrt(p*(1-p)/K); Z.append(z); q = np.argmax(abs(np.where(ok, z, 0))); print("seed", seed, "samples", K, "mean z^2 %.3f" % (z[ok]**2).mean(), "max |z| %.2f at edge %d; edge %d of seed 11: z = %.2f" % (abs(z[ok]).max(), q, np.argmax(abs(np.where(ok, Z[0], 0))), z[np.argmax(abs(np.where(ok, Z[0], 0)))]), flush=True)
T = sum(Z[1:])/2; ok = p*(1-p) > 1e-4; print("four new seeds together, 4194304 samples: mean z^2 %.3f, max |z| %.2f, edges %d" % ((T[ok]**2).mean(), abs(T[ok]).max(), ok.sum()))
