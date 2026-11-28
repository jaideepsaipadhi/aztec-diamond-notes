"""
Berggren-Nicoletti calculator for 2 x L periodic Aztec diamond weights.

Given weights wu[2][L], wv[2][L] (the conventions of periodic_dimer.py: u-edge
(u,v)-(u+1,v) has weight wu[u%2][v%L], v-edge (u,v)-(u,v+1) has wv[u%2][v%L]),
returns everything Theorem 1.2 of arXiv:2502.07241 needs:

    genus g, branch points, Im B (period matrix), velocity v of the shift,
    the Kenyon-Okounkov divisor of every white vertex, and the predicted shift
    e(n) for the colour class in which the prediction has been validated.

With two rows the curve is hyperelliptic (w-quadratic), so every integral is a
real-axis quadrature; no Schottky uniformisation is needed.

SELF-CHECKS run on every call (results returned in `checks`):
  * Kenyon-Okounkov: divisors of different white vertices differ by
    integer combinations of the angle images A, B (here torsion vectors).
  * Riemann: Im B symmetric positive definite (done inside period_matrix).

SCOPE.  The shift prediction e(n) = S0 - A/2 + (n/2) v (mod 1) is validated
against sampling for ONE colour class of diamond sizes (odd n in the sampler's
coordinates) on two genus-3 configurations (NOTES 7.2).  For the other colour
class the measured shift is offset by a weight-dependent amount that is not
explained; the calculator reports the validated class only.
"""
import itertools

import mpmath as mp
import numpy as np

from abel_v import abel_data
from hyper_curve import Dz, curve, quad_coeffs
from hyper_g3 import period_matrix, pmf
from periodic_dimer import Kzw, fundamental

mp.mp.dps = 30
MU = 2


def _mp(W):
    return [[mp.mpf(str(float(x))) for x in row] for row in W]


def _roots(wu, wv, L):
    """Branch points = roots of the discriminant D(z), a Laurent polynomial:
    read its coefficients off by FFT on |z| = 1, take all polynomial roots,
    keep the real ones, refine.  (The grid scan in hyper_curve misses roots
    that spread over several decades at higher genus.)"""
    g = L - 1
    Nf = 64
    zs = [mp.expjpi(mp.mpf(2 * i) / Nf) for i in range(Nf)]
    vals = np.array([complex(Dz(z, wu, wv, MU, L)) for z in zs])
    c = np.fft.fft(vals) / Nf
    k = np.arange(Nf); k[k > Nf // 2] -= Nf
    keep = np.abs(c) > 1e-12 * np.abs(c).max()
    lo, hi = k[keep].min(), k[keep].max()
    coef = [c[(kk) % Nf] for kk in range(hi, lo - 1, -1)]      # highest power first
    rts = np.roots(np.real(coef))
    real = sorted(float(r.real) for r in rts if abs(r.imag) < 1e-6 * max(1, abs(r)))
    f = lambda t: mp.re(Dz(t, wu, wv, MU, L))
    e = [mp.findroot(f, mp.mpf(x), tol=mp.mpf('1e-40')) for x in real]
    return g, sorted(e)


def _wbranch(z, wu, wv, L, s):
    A, Bc, C = quad_coeffs(z, wu, wv, MU, L)
    return (-Bc + s * mp.sqrt(Bc * Bc - 4 * A * C)) / (2 * A)


def _adjcol(z, w, wu, wv, L, j):
    K = Kzw(z, w, wu, wv, MU, L)
    n = K.rows
    out = []
    for b in range(n):
        M = mp.matrix(n - 1, n - 1)
        rr = [r for r in range(n) if r != b]
        cc = [c for c in range(n) if c != j]
        for a, r in enumerate(rr):
            for c2, c in enumerate(cc):
                M[a, c2] = K[r, c]
        out.append((-1) ** (b + j) * mp.det(M))
    return out


def _ainv(e, g):
    absD = lambda z: abs(mp.fprod([z - r for r in e]))
    Ahat = mp.zeros(g, g)
    for k in range(g):
        lo, hi = e[2 * k + 1], e[2 * k + 2]
        for jj in range(g):
            Ahat[k, jj] = (-1) ** k * 2 * mp.quad(lambda z: z ** jj / mp.sqrt(absD(z)),
                                                  [lo, (lo + hi) / 2, hi])
    return Ahat ** -1, absD


def _partial(e, k, z, Ainv, absD, g):
    lo = e[2 * k + 1]
    if abs(z - lo) < mp.mpf('1e-25'):
        return np.zeros(g)
    I = [mp.quad(lambda t: t ** jj / mp.sqrt(absD(t)) if absD(t) > 0 else mp.mpf(0), [lo, z]) for jj in range(g)]
    return np.array([float(sum(I[a] * Ainv[a, b] for a in range(g))) for b in range(g)])


def divisor(wu, wv, L, e, g, j, N=60):
    """One point per compact oval.  The oval is a closed loop: parametrise it by
    t in [-1, 1] with z = lo + len * (1 - cos(pi t)) / 2, sheet = sign(t), so
    t = 0 is the lower branch point and t = +-1 the upper one (both sheets meet
    at each end).  Smooth at both branch points."""
    from scipy.optimize import minimize_scalar
    pts = []
    for k in range(g):
        lo, hi = e[2 * k + 1], e[2 * k + 2]
        ln = hi - lo

        def f(t):
            t = mp.mpf(t)
            z = lo + ln * (1 - mp.cos(mp.pi * t)) / 2
            s = 1 if t >= 0 else -1
            c = _adjcol(z, _wbranch(z, wu, wv, L, s), wu, wv, L, j)
            return float(mp.sqrt(sum(abs(x) ** 2 for x in c)))
        ts = np.linspace(-1.0, 1.0, 4 * N + 1)
        vals = np.array([f(t) for t in ts])
        i = int(np.argmin(vals))
        r = minimize_scalar(f, bounds=(ts[max(i - 1, 0)], ts[min(i + 1, len(ts) - 1)]),
                            method='bounded', options=dict(xatol=1e-14))
        pts.append((k, 1 if r.x >= 0 else -1, lo + ln * (1 - mp.cos(mp.pi * mp.mpf(r.x))) / 2,
                    r.fun / np.median(vals)))
    return pts


def compute(WU, WV, verbose=True):
    L = len(WU[0])
    wu, wv = _mp(WU), _mp(WV)
    g, e = _roots(wu, wv, L)
    if len(e) != 2 * g + 2:
        raise ValueError(f"expected {2*g+2} real branch points, found {len(e)}")
    ImB = period_matrix(e, verbose=False)
    ImB = np.array([[float(ImB[i, j]) for j in range(g)] for i in range(g)])
    A, Bv = abel_data(e)
    v = (-2 * Bv) % 1.0
    Ainv, absD = _ainv(e, g)
    _, W = fundamental(MU, L)
    S = []
    worst = 0.0
    for j in range(len(W)):
        pts = divisor(wu, wv, L, e, g, j)
        worst = max(worst, max(p[3] for p in pts))
        S.append(sum(p[1] * _partial(e, p[0], p[2], Ainv, absD, g) for p in pts))
    S = np.array(S)
    # Kenyon-Okounkov self-check: S_j - S_0 in Z A + Z B + (Z/4)^g
    ko = 0.0
    for j in range(1, len(W)):
        T = S[j] - S[0]
        best = 1.0
        for m in range(-8, 9):
            for n in range(-8, 9):
                for den in (1, 2, 4):
                    c = (m * A + n * Bv) / den
                    d = ((T - c) * 4 + 0.5) % 1.0 - 0.5          # distance to (Z/4)^g
                    best = min(best, float(np.abs(d).max() / 4))
        ko = max(ko, best)
    shift0 = (S[0] - A / 2) % 1.0
    out = dict(L=L, genus=g, branch_points=[float(x) for x in e], ImB=ImB,
               A=A, B=Bv, velocity=v, S=S, shift0=shift0,
               checks=dict(KO_lattice_residual=ko, divisor_min_ratio=worst))
    if verbose:
        report(out)
    return out


def shift(out, n):
    """Predicted shift for diamond size n (validated colour class)."""
    return (out["shift0"] + n / 2 * out["velocity"]) % 1.0


def report(o):
    np.set_printoptions(precision=6, suppress=True)
    print(f"2 x {o['L']} weights: genus {o['genus']}")
    print("  Im B =\n", o["ImB"])
    print("  velocity v (per 2 sizes) =", o["velocity"])
    print("  shift constant (validated class) =", o["shift0"])
    print("  checks:", o["checks"])


if __name__ == "__main__":
    W = np.load("g3_best_weights.npy")
    o = compute(W[0], W[1])
    print("  expected shift0 (NOTES 7.2):  [0.1178 0.2055 0.7896]")
