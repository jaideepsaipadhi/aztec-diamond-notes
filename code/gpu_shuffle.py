"""Exact sampler for periodically weighted Aztec diamonds: generalized domino shuffling on CPU or GPU (NVIDIA Warp, same kernels on both).
   pip install warp-lang numpy
   python gpu_shuffle.py bench --n 1000 --words 4            (device chosen automatically; --device cpu / cuda:0)
   python gpu_shuffle.py facet --n 192 --samples 65536       (height of the gas facet, two-periodic weights a=.7)
Conventions as in genshuffle.py: A_n = {|x-1/2|+|y-1/2| <= n}, dominoes are edges, faces named by the lower left corner.
Data layout. Active faces at level m: |x|+|y| <= m-1, x+y = m-1 mod 2; i=(x+y+m-1)/2, j=(x-y+m-1)/2 in 0..m-1. Every edge belongs to one active face, so a
 matching = four words (bottom, top, left, right) per active face. One uint32 = 32 independent samples. Going from level m-1 to m the face (i,j) reads
 bottom = top of (i-1,j), top = bottom of (i,j-1), left = right of (i-1,j-1), right = left of (i,j).
Weights: arrays WU[x][y], WV[x][y] (edges to the right / upwards from (x,y)), any even periods. Urban renewal keeps the period, so the creation
 probabilities need n*Px*Py numbers, not n^3/3. Random bits: Philox4x32-10, counter = (face, level, call), key = (seed, word). Probabilities are cut at 32 bits."""
import argparse, time
import numpy as np, warp as wp
wp.config.quiet = True; wp.config.enable_backward = False

@wp.func
def mulhi(a: wp.uint32, b: wp.uint32) -> wp.uint32: return wp.uint32((wp.uint64(a)*wp.uint64(b)) >> wp.uint64(32))

@wp.func
def philox(c: wp.vec4ui, k0: wp.uint32, k1: wp.uint32) -> wp.vec4ui:
    a = c[0]; b = c[1]; d = c[2]; e = c[3]; p = k0; q = k1
    for r in range(10):
        h0 = mulhi(wp.uint32(0xD2511F53), a); l0 = wp.uint32(0xD2511F53)*a; h1 = mulhi(wp.uint32(0xCD9E8D57), d); l1 = wp.uint32(0xCD9E8D57)*d
        na = h1 ^ b ^ p; nd = h0 ^ e ^ q; a = na; b = l1; d = nd; e = l0
        p = p + wp.uint32(0x9E3779B9); q = q + wp.uint32(0xBB67AE85)
    return wp.vec4ui(a, b, d, e)

@wp.func
def bernoulli(p: wp.uint32, need: wp.uint32, x: wp.uint32, y: wp.uint32, m: wp.uint32, seed: wp.uint32, word: wp.uint32) -> wp.uint32:
    """32 independent bits, each 1 with probability p/2^32: compare a uniform number with p, highest bit first; stops when all bits in need are decided."""
    und = need; res = wp.uint32(0); v = wp.vec4ui()
    for k in range(32):
        if und == wp.uint32(0): break
        if k % 4 == 0: v = philox(wp.vec4ui(x, y, m, wp.uint32(k//4)), seed, word)
        u = v[k % 4]
        if ((p >> wp.uint32(31-k)) & wp.uint32(1)) == wp.uint32(1): res = res | (und & ~u); und = und & u
        else: und = und & ~u
    return res

@wp.kernel
def step(src: wp.array4d(dtype=wp.uint32), dst: wp.array4d(dtype=wp.uint32), prob: wp.array3d(dtype=wp.uint32), m: int, Px: int, Py: int, seed: wp.uint32, word0: int):
    s, i, j = wp.tid(); b = wp.uint32(0); t = wp.uint32(0); l = wp.uint32(0); r = wp.uint32(0)
    if i > 0 and j < m-1: b = src[s, 1, i-1, j]
    if j > 0 and i < m-1: t = src[s, 0, i, j-1]
    if i > 0 and j > 0: l = src[s, 3, i-1, j-1]
    if i < m-1 and j < m-1: r = src[s, 2, i, j]
    two = (b & t) | (l & r); zero = ~(b | t | l | r); x = i+j-(m-1); y = i-j; c = wp.uint32(0)
    if zero != wp.uint32(0): c = bernoulli(prob[m, ((x % Px)+Px) % Px, ((y % Py)+Py) % Py], zero, wp.uint32(i), wp.uint32(j), wp.uint32(m), seed, wp.uint32(word0+s))
    d = zero & ~c; keep = ~two
    dst[s, 0, i, j] = (t & keep) | c; dst[s, 1, i, j] = (b & keep) | c; dst[s, 2, i, j] = (r & keep) | d; dst[s, 3, i, j] = (l & keep) | d

@wp.kernel
def functional(M: wp.array4d(dtype=wp.uint32), slot: wp.array(dtype=wp.vec3i), coef: wp.array(dtype=wp.int32), out: wp.array2d(dtype=wp.int32)):
    s, e = wp.tid(); q = slot[e]; w = M[s, q[0], q[1], q[2]]
    for k in range(32):
        if ((w >> wp.uint32(k)) & wp.uint32(1)) == wp.uint32(1): wp.atomic_add(out, s, k, coef[e])

def creation_probabilities(n, WU, WV, dtype=np.float64):
    """p_m(x mod Px, y mod Py) for m=1..n: periodic urban renewal."""
    WU, WV = np.array(WU, dtype), np.array(WV, dtype); f = (1+WU.shape[0] % 2, 1+WU.shape[1] % 2); WU, WV = np.tile(WU, f), np.tile(WV, f); Px, Py = WU.shape
    X, Y = np.meshgrid(np.arange(Px), np.arange(Py), indexing='ij'); P = np.zeros((n+1, Px, Py), dtype)
    for m in range(n, 0, -1):
        A = (X+Y+m-1) % 2 == 0; b, t, l, r = WU, np.roll(WU, -1, 1), WV, np.roll(WV, -1, 0); D = b*t+l*r; P[m] = np.where(A, b*t/D, 0)
        nb, nt, nl, nr = (np.where(A, v/D, 0) for v in (t, b, r, l)); WU = nb+np.roll(nt, 1, 1); WV = nl+np.roll(nr, 1, 0)
        c = np.exp(np.mean(np.log(WU))/2+np.mean(np.log(WV))/2); WU = WU/c; WV = WV/c
    return P

class Sampler:
    def __init__(s, n, WU, WV, words=1, device=None, seed=0):
        s.n, s.words, s.seed, s.calls = n, words, seed, 0; s.dev = wp.get_device(device); P = creation_probabilities(n, WU, WV); s.Px, s.Py = P.shape[1:]
        s.prob = wp.array(np.minimum(np.rint(P*2.**32), 2.**32-1).astype(np.uint32), dtype=wp.uint32, device=s.dev)
        s.buf = [wp.zeros((words, 4, n, n), dtype=wp.uint32, device=s.dev) for _ in range(2)]
    def sample(s):
        """32*words new samples; returns the word array (words, 4, n, n) on the device (valid until the next call)."""
        a, b = s.buf
        for m in range(1, s.n+1): wp.launch(step, dim=(s.words, m, m), inputs=[a, b, s.prob, m, s.Px, s.Py, wp.uint32(s.seed), s.calls*s.words], device=s.dev); a, b = b, a
        s.calls += 1; return a
    def slot(s, k, x, y):
        """Position of an edge: k=0 to the right of (x,y), k=1 upwards from (x,y)."""
        m = s.n
        if (x+y+m-1) % 2 == 0: c = (0 if k == 0 else 2)
        elif k == 0: y -= 1; c = 1
        else: x -= 1; c = 3
        i, j = (x+y+m-1)//2, (x-y+m-1)//2; return (c, i, j) if 0 <= i < m and 0 <= j < m else None
    def linear(s, edges):
        """edges = {(k,x,y): integer}; returns a function that evaluates the sum over the matching for all samples of a word array."""
        it = [(s.slot(*e), c) for e, c in edges.items() if c]; it = [v for v in it if v[0]]; sl = wp.array(np.array([v[0] for v in it], np.int32), dtype=wp.vec3i, device=s.dev); co = wp.array(np.array([v[1] for v in it], np.int32), dtype=wp.int32, device=s.dev)
        def ev(M):
            out = wp.zeros((s.words, 32), dtype=wp.int32, device=s.dev); wp.launch(functional, dim=(s.words, len(it)), inputs=[M, sl, co, out], device=s.dev); return out.numpy().ravel()
        return ev

class BoxHeight:
    """Sum of the height over the faces [x0,x1] x [y0,y1] (inclusive), along rows from the left; h(x+1,y)=h(x,y)+s(1-4M), s=(-1)^(x+1+y). Constants between rows are fixed from one sample
     and checked on all the others of the first batch."""
    def __init__(s, S, x0, x1, y0, y1):
        s.S, s.nf = S, (x1-x0+1)*(y1-y0+1); n = S.n; e = {}; base = {}
        for y in range(y0, y1+1):
            L = -n-1; base[y] = 0
            for x in range(L, x1):            # crossing the vertical edge above (x+1,y)
                sg = 1 if (x+1+y) % 2 == 0 else -1; cnt = x1-max(x+1, x0)+1; base[y] += sg*cnt; e[(1, x+1, y)] = -4*sg*cnt
        s.ev = S.linear(e); s.const = sum(base.values()); M = S.sample(); cross = 0
        for y in range(y0, y1):               # height difference of rows y+1 and y at the left start, from the column x0
            a = {}
            for yy, q in ((y, 1), (y+1, -1)):
                for x in range(-n-1, x0): sg = 1 if (x+1+yy) % 2 == 0 else -1; a[(1, x+1, yy)] = -4*sg*q; cross_c = 0
            k = sum((1 if (x+1+y) % 2 == 0 else -1) for x in range(-n-1, x0))-sum((1 if (x+2+y) % 2 == 0 else -1) for x in range(-n-1, x0)); sg = -1 if (x0+y+1) % 2 == 0 else 1; a[(0, x0, y+1)] = -4*sg
            v = S.linear(a)(M)+k+sg; assert (v == v[0]).all(), "row constants differ between samples"; s.const += int(v[0])*(y1-y)*(x1-x0+1)
    def __call__(s, M): return (s.ev(M)+s.const)/s.nf

def two_periodic(a, shift=(0, 0)):
    """Berggren-Nicoletti section 4.6 weights in their own alignment (bn_frame.py), optionally translated."""
    from bn_frame import johansson_bn, sampler_weights
    WU, WV = sampler_weights(*johansson_bn(a), 2, 2); return np.roll(WU, shift, (0, 1)), np.roll(WV, shift, (0, 1))

if __name__ == '__main__':
    A = argparse.ArgumentParser(); A.add_argument('mode', choices=['bench', 'facet']); A.add_argument('--n', type=int, default=192); A.add_argument('--words', type=int, default=4); A.add_argument('--samples', type=int, default=16384)
    A.add_argument('--a', type=float, default=.7); A.add_argument('--R', type=int, default=0); A.add_argument('--device', default=None); A.add_argument('--seed', type=int, default=1); g = A.parse_args(); WU, WV = two_periodic(g.a)
    S = Sampler(g.n, WU, WV, g.words, g.device, g.seed); S.sample(); wp.synchronize(); print("device", S.dev, "n", g.n, "samples per call", 32*g.words)
    if g.mode == 'bench':
        t = time.time(); k = 0
        while time.time()-t < 5 or k < 2: S.sample(); wp.synchronize(); k += 1
        dt = (time.time()-t)/k; print("%.3f s per call, %.4f ms per sample, %.2f ns per face update per sample" % (dt, dt/(32*g.words)*1e3, dt/(32*g.words)/(g.n*(g.n+1)*(2*g.n+1)/6)*1e9))
    else:
        R = g.R or g.n//12; H = BoxHeight(S, -R, R-1, -R, R-1); v = []; t = time.time()
        while 32*g.words*len(v) < g.samples: v.append(H(S.sample()))
        v = np.concatenate(v); c = v[np.argmin(abs(v-np.median(v)))]; k = np.rint((v-c)/4).astype(int); off = v-c-4*k; u, w = np.unique(k, return_counts=True); P = dict(zip(u, w/len(v)))
        print("%d samples in %.1f s; spread around the lattice 4Z+const: %.3f" % (len(v), time.time()-t, off.std())); print({int(q): round(float(p), 5) for q, p in P.items()}); m = max(P, key=P.get); r = [P.get(m+q, 0)/P[m] for q in (1, -1)]; print("neighbour ratios %.5f +- %.5f, %.5f +- %.5f" % (r[0], (r[0]/P[m]/len(v))**.5, r[1], (r[1]/P[m]/len(v))**.5))
