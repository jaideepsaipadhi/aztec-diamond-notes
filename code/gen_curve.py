"""
Period matrix of the spectral curve for GENERAL mu x mv periodic weights
(not just hyperelliptic 2 x L), using that the curve is Harnack.

* Holomorphic differentials:  omega_a = z^a1 w^a2 dz / (z w P_w),  a interior to
  the Newton polygon N(P).
* A-cycles = the compact real ovals = the real lifts of the boundaries of the
  bounded amoeba holes.  Oval j is parametrised by the polar angle phi about the
  hole centre c_j: on the ray c_j + rho (cos phi, sin phi) the oval point is the
  first real zero of P(s_z e^{r1}, s_w e^{r2}) (signs fixed per oval).  The
  integrand is smooth and periodic in phi, so the trapezoid rule is spectral.
* B-cycles via Leray: for x in hole j and x0 in an unbounded component,
      int_{T_x} eta - int_{T_x0} eta = 2 pi i int_{B_j} Res eta,
  eta = z^a w^b dz dw / (z w P), Res eta = omega_a.  Torus integrals are again
  spectral (2-D trapezoid on a smooth periodic integrand).
* B = Omega_B Omega_A^{-1}, sign fixed by Im B > 0.

VALIDATION: on the 2 x 4 configuration A this must reproduce hyper_g3's Im B
(real-axis quadrature on the hyperelliptic model), off-diagonals included.
"""
import numpy as np
from scipy.optimize import brentq

from hole_tune2 import components


def kz(z, w, wu, wv, mu, mv):
    cells = [(u, v) for u in range(mu) for v in range(mv)]
    B = [c for c in cells if (c[0] + c[1]) % 2 == 0]
    W = [c for c in cells if (c[0] + c[1]) % 2 == 1]
    wi = {c: k for k, c in enumerate(W)}
    K = np.zeros((len(B), len(W)), complex)
    for r, (u, v) in enumerate(B):
        for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            uu, vv = u + du, v + dv
            cu, cv = uu % mu, vv % mv
            mx, my = (uu - cu) // mu, (vv - cv) // mv
            if du:
                val = wu[min(u, uu) % mu][v % mv]
                ph = 1.0
            else:
                val = wv[u % mu][min(v, vv) % mv]
                ph = 1j
            K[r, wi[(cu, cv)]] += val * ph * z ** mx * w ** my
    return K


class Curve:
    def __init__(self, wu, wv, mu, mv, Nf=32):
        self.wu, self.wv, self.mu, self.mv = wu, wv, mu, mv
        a = 2 * np.pi * np.arange(Nf) / Nf
        Pv = np.array([[np.linalg.det(kz(np.exp(1j * s), np.exp(1j * t), wu, wv, mu, mv))
                        for t in a] for s in a])
        C = np.fft.fft2(Pv) / Nf ** 2          # C[i,j] = coeff of z^i w^j
        self.mon = {}
        for i in range(Nf):
            for j in range(Nf):
                if abs(C[i, j]) > 1e-10 * np.abs(C).max():
                    ii = i if i <= Nf // 2 else i - Nf
                    jj = j if j <= Nf // 2 else j - Nf
                    self.mon[(ii, jj)] = C[i, j].real if abs(C[i, j].imag) < 1e-9 * abs(C[i, j]) else C[i, j]
        self.exps = np.array(list(self.mon.keys()))
        self.coef = np.array(list(self.mon.values()))
        from periodic_dimer import hull_and_interior
        self.verts, self.interior = hull_and_interior({k: 1 for k in self.mon})
        self.interior = sorted(self.interior)
        self.g = len(self.interior)

    def P(self, z, w):
        z = np.asarray(z)[..., None]; w = np.asarray(w)[..., None]
        return np.sum(self.coef * z ** self.exps[:, 0] * w ** self.exps[:, 1], -1)

    def Pw(self, z, w):
        z = np.asarray(z)[..., None]; w = np.asarray(w)[..., None]
        return np.sum(self.coef * self.exps[:, 1] * z ** self.exps[:, 0] * w ** (self.exps[:, 1] - 1), -1)

    # ------------------------------------------------------------ holes
    def wroots(self, z):
        """All roots w of P(z, .) (Laurent in w), for one complex z."""
        bs = self.exps[:, 1]
        lo, hi = bs.min(), bs.max()
        cw = np.zeros(hi - lo + 1, complex)
        for (a, b), c in zip(self.exps, self.coef):
            cw[b - lo] += c * z ** a
        return np.roots(cw[::-1])

    def slice_r2(self, r1, nth=721):
        th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
        return np.log(np.abs(np.concatenate([self.wroots(np.exp(r1 + 1j * t)) for t in th])))

    def holes(self, r1lim=4.0, r2lim=4.0, n1=161, n2=201, nth=721, pad=1, mincells=8):
        """Bounded components of the amoeba complement (grid flood fill)."""
        r1s = np.linspace(-r1lim, r1lim, n1)
        r2s = np.linspace(-r2lim, r2lim, n2)
        cov = np.zeros((n1, n2), bool)
        for i, r1 in enumerate(r1s):
            j = np.clip(np.searchsorted(r2s, self.slice_r2(r1, nth)), 0, n2 - 1)
            for k in range(-pad, pad + 1):
                cov[i, np.clip(j + k, 0, n2 - 1)] = True
        lab = -np.ones((n1, n2), int)
        out = []
        for i in range(n1):
            for j in range(n2):
                if cov[i, j] or lab[i, j] >= 0:
                    continue
                st = [(i, j)]; lab[i, j] = 1; cells = []; touch = False
                while st:
                    a, b = st.pop(); cells.append((a, b))
                    if a in (0, n1 - 1) or b in (0, n2 - 1):
                        touch = True
                    for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        p, q = a + da, b + db
                        if 0 <= p < n1 and 0 <= q < n2 and not cov[p, q] and lab[p, q] < 0:
                            lab[p, q] = 1; st.append((p, q))
                if touch or len(cells) < mincells:
                    continue
                cc = np.array(cells)
                out.append((float(r1s[cc[:, 0]].mean()), float(r2s[cc[:, 1]].mean())))
        return sorted(out)

    def oval(self, c, N=256):
        """Real lift of the boundary of the hole centred at c: (phi, z, w)."""
        phis = 2 * np.pi * np.arange(N) / N
        best = None
        for sz in (1, -1):
            for sw in (1, -1):
                pts = []
                ok = True
                for ph in phis:
                    d = np.array([np.cos(ph), np.sin(ph)])
                    f = lambda rho: self.P(sz * np.exp(c[0] + rho * d[0]),
                                           sw * np.exp(c[1] + rho * d[1])).real
                    rs = np.linspace(1e-3, 6.0, 600)
                    vals = np.array([f(r) for r in rs])
                    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
                    if len(idx) == 0:
                        ok = False
                        break
                    r = brentq(f, rs[idx[0]], rs[idx[0] + 1], xtol=1e-15)
                    pts.append(r)
                if ok:
                    rho = np.array(pts)
                    if best is None or rho.mean() < best[0].mean():
                        best = (rho, sz, sw)
        rho, sz, sw = best
        r1 = c[0] + rho * np.cos(phis)
        r2 = c[1] + rho * np.sin(phis)
        return phis, r1, r2, sz, sw

    def A_periods(self, c, N=256):
        phis, r1, r2, sz, sw = self.oval(c, N)
        z = sz * np.exp(r1)
        w = sw * np.exp(r2)
        k = np.fft.fftfreq(N, 1.0 / N)
        dr1 = np.real(np.fft.ifft(1j * k * np.fft.fft(r1)))
        dz = z * dr1                                   # dz/dphi
        Pw = self.Pw(z, w)
        out = []
        for (a, b) in self.interior:
            f = z ** a * w ** b / (z * w * Pw) * dz
            out.append(np.mean(f) * 2 * np.pi)
        return np.array(out)

    def torus_mean(self, x, N=96):
        a = 2 * np.pi * np.arange(N) / N
        Z = np.exp(x[0] + 1j * a)[:, None]
        Wv = np.exp(x[1] + 1j * a)[None, :]
        Pv = self.P(Z, Wv)
        return np.array([np.mean(Z ** a1 * Wv ** b1 / Pv) for (a1, b1) in self.interior])

    def period_matrix(self, holes=None, x0=None, N=256):
        if holes is None:
            holes = self.holes()
        assert len(holes) == self.g, f"found {len(holes)} holes for genus {self.g}"
        if x0 is None:
            x0 = (holes[0][0], holes[0][1] + 8.0)
        OA = np.array([self.A_periods(c, N) for c in holes])            # [cycle, form]
        m0 = self.torus_mean(x0)
        # int_{T_x} eta = (2 pi i)^2 * mean ;  divided by 2 pi i  ->  B-period
        OB = np.array([(2j * np.pi) * (self.torus_mean(c) - m0) for c in holes])
        B = OB @ np.linalg.inv(OA)
        if np.trace(B.imag) < 0:
            B = -B
        return B, OA, OB


if __name__ == "__main__":
    import g3_sample as GS
    cv = Curve(GS.WU, GS.WV, 2, 4)
    print("genus", cv.g, "interior", cv.interior)
    hs = cv.holes()
    print("holes", np.round(hs, 3))
    B, OA, OB = cv.period_matrix(hs)
    np.set_printoptions(precision=6, suppress=True)
    print("B =\n", B)
    print("hyper_g3 Im B =\n", np.load("g3_best_ImB.npy"))
