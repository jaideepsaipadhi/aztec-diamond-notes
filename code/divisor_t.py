"""
Spectral data t = Delta - u(D_v) - d(v) for the genus-3 (2,4) configurations.

D_v: common zeros on the spectral curve of the column of adj K(z,w) indexed by
the white vertex v (Kenyon-Okounkov).  One point per compact real oval.
Only Re u matters (e is real; Im B is purely imaginary).
"""
import sys
import numpy as np
import mpmath as mp
from periodic_dimer import Kzw, fundamental
from hyper_curve import quad_coeffs, Dz, curve

mp.mp.dps = 30


def load(fn):
    W = np.load(fn)
    wu = [[mp.mpf(str(x)) for x in q] for q in W[0].tolist()]
    wv = [[mp.mpf(str(x)) for x in q] for q in W[1].tolist()]
    return wu, wv


def roots_of(wu, wv):
    g, r0, _ = curve(wu, wv, 2, 4, verbose=False)
    f = lambda t: mp.re(Dz(t, wu, wv, 2, 4))
    return [mp.findroot(f, mp.mpf(str(x)), tol=mp.mpf('1e-40')) for x in r0]


def wbranch(z, wu, wv, s):
    A, Bc, C = quad_coeffs(z, wu, wv, 2, 4)
    y = mp.sqrt(Bc * Bc - 4 * A * C)
    return (-Bc + s * y) / (2 * A)


def adjcol(z, w, wu, wv, j):
    """column of adj K indexed by white j: adj[j, b] for all black b
    (adj K = det K * K^{-1}; rows of K are black, cols white, so adj is
    white x black)."""
    K = Kzw(z, w, wu, wv, 2, 4)
    n = K.rows
    out = []
    for b in range(n):
        # cofactor C_{b j} -> adj[j, b]
        M = mp.matrix(n - 1, n - 1)
        rr = [r for r in range(n) if r != b]
        cc = [c for c in range(n) if c != j]
        for a, r in enumerate(rr):
            for c2, c in enumerate(cc):
                M[a, c2] = K[r, c]
        out.append((-1) ** (b + j) * mp.det(M))
    return out


if __name__ == "__main__":
    fn = sys.argv[1] if len(sys.argv) > 1 else 'g3_best_weights.npy'
    wu, wv = load(fn)
    e = roots_of(wu, wv)
    print("roots", [mp.nstr(x, 8) for x in e])
    for i in range(len(e) - 1):
        m = (e[i] + e[i + 1]) / 2
        print(f"  ({mp.nstr(e[i],5)},{mp.nstr(e[i+1],5)}) sign D = {mp.sign(mp.re(Dz(m,wu,wv,2,4)))}")


def scan(wu, wv, e, j, N=200):
    found = []
    for k in range(3):
        lo, hi = e[2 * k + 1], e[2 * k + 2]
        for s in (1, -1):
            best = None
            zs = [lo + (hi - lo) * (mp.mpf(i) + mp.mpf('0.5')) / N for i in range(N)]
            vals = []
            for z in zs:
                w = wbranch(z, wu, wv, s)
                c = adjcol(z, w, wu, wv, j)
                vals.append(float(mp.sqrt(sum(abs(x) ** 2 for x in c))))
            vals = np.array(vals)
            i = int(np.argmin(vals))
            found.append((k, s, float(zs[i]), vals[i], np.median(vals)))
    return found


def refine(wu, wv, k, s, z0, j, e, width):
    f = lambda z: float(mp.sqrt(sum(abs(x) ** 2 for x in adjcol(z, wbranch(z, wu, wv, s), wu, wv, j))))
    from scipy.optimize import minimize_scalar
    lo, hi = float(e[2 * k + 1]), float(e[2 * k + 2])
    a, b = max(lo + 1e-9, z0 - width), min(hi - 1e-9, z0 + width)
    r = minimize_scalar(lambda z: f(mp.mpf(z)), bounds=(a, b), method='bounded',
                        options=dict(xatol=1e-13))
    return r.x, r.fun


def Ainv_of(e):
    g = 3
    absD = lambda z: abs(mp.fprod([z - r for r in e]))
    Ahat = mp.zeros(g, g)
    for k in range(g):
        lo, hi = e[2 * k + 1], e[2 * k + 2]
        for jj in range(g):
            Ahat[k, jj] = (-1) ** k * 2 * mp.quad(lambda z: z ** jj / mp.sqrt(absD(z)), [lo, (lo + hi) / 2, hi])
    return Ahat ** -1, absD


def partial(e, k, z, Ainv, absD):
    lo = e[2 * k + 1]
    I = [mp.quad(lambda t: t ** jj / mp.sqrt(absD(t)), [lo, z]) for jj in range(3)]
    return np.array([float(sum(I[a] * Ainv[a, b] for a in range(3))) for b in range(3)])


def divisor(wu, wv, e, j, N=80):
    pts = []
    for (k, s, z0, val, med) in scan(wu, wv, e, j, N):
        pass
    out = {}
    for (k, s, z0, val, med) in scan(wu, wv, e, j, N):
        if k not in out or val / med < out[k][2]:
            out[k] = (s, z0, val / med)
    res = []
    for k in range(3):
        s, z0, _ = out[k]
        h = float(e[2 * k + 2] - e[2 * k + 1]) / N * 2
        z, v = refine(wu, wv, k, s, z0, j, e, h)
        res.append((k, s, z, v))
    return res


def refine_tau(wu, wv, k, j, e, tmax):
    """near the lower branch point of oval k: z = lo + tau^2, sheet = sign(tau)."""
    from scipy.optimize import minimize_scalar
    lo = e[2 * k + 1]
    def f(t):
        t = mp.mpf(t)
        z = lo + t * t
        s = 1 if t >= 0 else -1
        c = adjcol(z, wbranch(z, wu, wv, s), wu, wv, j)
        return float(mp.sqrt(sum(abs(x) ** 2 for x in c)))
    r = minimize_scalar(f, bounds=(-tmax, tmax), method='bounded', options=dict(xatol=1e-14))
    return r.x, r.fun


def adjrow(z, w, wu, wv, b):
    """row of adj K indexed by black b: adj[j, b] for all white j."""
    K = Kzw(z, w, wu, wv, 2, 4)
    n = K.rows
    out = []
    for j in range(n):
        M = mp.matrix(n - 1, n - 1)
        rr = [r for r in range(n) if r != b]
        cc = [c for c in range(n) if c != j]
        for a, r in enumerate(rr):
            for c2, c in enumerate(cc):
                M[a, c2] = K[r, c]
        out.append((-1) ** (b + j) * mp.det(M))
    return out


def divisor_gen(wu, wv, e, idx, vec, N=80):
    from scipy.optimize import minimize_scalar
    res = []
    for k in range(3):
        lo, hi = e[2 * k + 1], e[2 * k + 2]
        L = float(hi - lo)
        def f(t):
            t = mp.mpf(t)
            # tau runs over the whole oval: t in [-1,1]; |t| -> z via z = lo + L t^2,
            # sheet sign(t).  Covers both sheets, smooth at lo.
            z = lo + L * t * t
            s = 1 if t >= 0 else -1
            c = vec(z, wbranch(z, wu, wv, s), wu, wv, idx)
            return float(mp.sqrt(sum(abs(x) ** 2 for x in c)))
        ts = np.linspace(-0.999, 0.999, 2 * N + 1)
        vals = np.array([f(t) for t in ts])
        i = int(np.argmin(vals))
        r = minimize_scalar(f, bounds=(ts[max(i - 1, 0)], ts[min(i + 1, len(ts) - 1)]),
                            method='bounded', options=dict(xatol=1e-14))
        t = r.x
        res.append((k, 1 if t >= 0 else -1, float(lo + L * t * t), r.fun / np.median(vals)))
    return res
