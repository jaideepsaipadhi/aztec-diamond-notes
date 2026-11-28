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
    def __init__(self, wu, wv, mu, mv, Nf=32, kfun=None):
        """kfun(z, w) -> Kasteleyn matrix overrides the diagonal-coordinate
        square-lattice model (used for Berggren-Nicoletti's own frame)."""
        self.wu, self.wv, self.mu, self.mv = wu, wv, mu, mv
        if kfun is None:
            kfun = lambda z, w: kz(z, w, wu, wv, mu, mv)
        a = 2 * np.pi * np.arange(Nf) / Nf
        Pv = np.array([[np.linalg.det(kfun(np.exp(1j * s), np.exp(1j * t)))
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
            # a corner region far from every tentacle (NOT a fixed direction:
            # for a square Newton polygon (0, +8) runs along a tentacle)
            _, reps = unbounded_reps(self)
            x0 = next(x for s_, x in reps if s_ is None)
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


# ------------------------------------------------------------ velocity
def complement(cv, rlim=6.0, n=241, nth=721, pad=1, mincells=3):
    """All complement components of the amoeba on a grid: bounded (holes) and
    unbounded, each with a representative point (the cell farthest from the
    grid centre for unbounded ones)."""
    r1s = np.linspace(-rlim, rlim, n); r2s = np.linspace(-rlim, rlim, n)
    cov = np.zeros((n, n), bool)
    for i, r1 in enumerate(r1s):
        j = np.clip(np.searchsorted(r2s, cv.slice_r2(r1, nth)), 0, n - 1)
        for k in range(-pad, pad + 1):
            cov[i, np.clip(j + k, 0, n - 1)] = True
    lab = -np.ones((n, n), int)
    bounded, unbounded = [], []
    for i in range(n):
        for j in range(n):
            if cov[i, j] or lab[i, j] >= 0:
                continue
            st = [(i, j)]; lab[i, j] = 1; cells = []; touch = False
            while st:
                a, b = st.pop(); cells.append((a, b))
                if a in (0, n - 1) or b in (0, n - 1):
                    touch = True
                for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    p, q = a + da, b + db
                    if 0 <= p < n and 0 <= q < n and not cov[p, q] and lab[p, q] < 0:
                        lab[p, q] = 1; st.append((p, q))
            cc = np.array(cells)
            pts = np.c_[r1s[cc[:, 0]], r2s[cc[:, 1]]]
            if touch:
                # deep representative: border cell at the component's angular middle
                k = np.argmax(np.hypot(pts[:, 0], pts[:, 1]))
                ang = np.arctan2(pts[:, 1], pts[:, 0])
                far = pts[np.hypot(pts[:, 0], pts[:, 1]) > 0.8 * rlim]
                if len(far) == 0:
                    far = pts
                fa = np.arctan2(far[:, 1], far[:, 0])
                m = np.angle(np.mean(np.exp(1j * fa)))
                rep = far[np.argmin(np.abs(np.angle(np.exp(1j * (fa - m)))))]
                unbounded.append((float(m), tuple(rep)))
            elif len(cells) >= mincells:
                bounded.append(tuple(pts.mean(0)))
    unbounded.sort()
    return sorted(bounded), unbounded


def ronkin_grad(cv, x, N=128):
    a = 2 * np.pi * np.arange(N) / N
    Z = np.exp(x[0] + 1j * a)[:, None]; W = np.exp(x[1] + 1j * a)[None, :]
    P = cv.P(Z, W)
    t = cv.coef * Z[..., None] ** cv.exps[:, 0] * W[..., None] ** cv.exps[:, 1]
    return np.array([np.mean(np.sum(t * cv.exps[:, 0], -1) / P).real,
                     np.mean(np.sum(t * cv.exps[:, 1], -1) / P).real])


def true_holes(cv, cands):
    """Keep candidates whose Ronkin gradient is an interior lattice point
    (a genuine bounded complement component), one per interior point."""
    out = {}
    for x in cands:
        gr = ronkin_grad(cv, x)
        k = (int(round(gr[0])), int(round(gr[1])))
        if np.abs(gr - k).max() < 1e-6 and k in cv.interior and k not in out:
            out[k] = x
    return [out[k] for k in sorted(out)]


def torus_means(cv, x, ms, N=128):
    a = 2 * np.pi * np.arange(N) / N
    Z = np.exp(x[0] + 1j * a)[:, None]; Wv = np.exp(x[1] + 1j * a)[None, :]
    Pv = cv.P(Z, Wv)
    return np.array([np.mean(Z ** m0 * Wv ** m1 / Pv) for (m0, m1) in ms]).real


def unbounded_reps(cv, R=14.0):
    """Representatives of every unbounded complement component, from the
    tentacle asymptotics: on side S (outward normal n, primitive edge vector
    e) the tentacles are the lines <x, e> = log|t_r|, t_r the roots of the
    side polynomial.  Corner regions sit between consecutive sides, strips
    between parallel tentacles of one side.  Returned in cyclic order with the
    side index of the tentacle that FOLLOWS each component."""
    verts = [np.array(v, float) for v in cv.verts]
    c0 = np.mean(verts, 0)
    nv = len(verts)
    sides = []
    for i in range(nv):
        a, b = verts[i], verts[(i + 1) % nv]
        ed = b - a
        L = int(np.gcd(int(abs(ed[0])), int(abs(ed[1]))))
        e = ed / L
        n = np.array([e[1], -e[0]])
        if n @ (a - c0) < 0:
            n = -n
        coeffs = np.array([cv.mon.get((int(a[0] + k * e[0]), int(a[1] + k * e[1])), 0.0)
                           for k in range(L + 1)])
        t = np.roots(coeffs[::-1])
        taus = np.sort(np.log(np.abs(t)))
        sides.append(dict(n=n / np.linalg.norm(n), e=e, taus=taus, ang=np.arctan2(n[1], n[0])))
    order = np.argsort([s_['ang'] for s_ in sides])
    sides = [sides[i] for i in order]
    reps = []
    for i, sd in enumerate(sides):
        nxt = sides[(i + 1) % len(sides)]
        # strips of side i (between its consecutive tentacles)
        for k in range(len(sd['taus']) - 1):
            mid = 0.5 * (sd['taus'][k] + sd['taus'][k + 1])
            x = R * sd['n'] + mid / (sd['e'] @ sd['e']) * sd['e']
            reps.append((i, tuple(x)))
        # corner between side i and side i+1
        d = sd['n'] + nxt['n']
        d = d / np.linalg.norm(d)
        reps.append((None, tuple(2 * R * d)))
    return sides, reps


def velocity(cv, holes=None, comp=None, sign=1):
    """Re u(D), D = sum over the points at infinity of eps(side), eps
    alternating +1, -1 around the Newton polygon (domino shuffling, cf.
    George-Inchiostro Ex. 4.10).  Everything is a torus mean:
        jump of mean(z^m/P) across a tentacle  = residue of omega_m there,
        mean on hole j minus mean on a reference unbounded component
                                               = (1/2 pi i) int_{B_j} omega_m,
    and the A-period correction only touches the imaginary part."""
    if comp is None:
        comp = complement(cv)
    bnd, unb = comp
    if holes is None:
        holes = bnd
    # lattice points of N on the boundary
    xs = [p[0] for p in cv.mon]; ys = [p[1] for p in cv.mon]
    verts = cv.verts
    from periodic_dimer import _strictly_inside
    allpts = [(x, y) for x in range(min(xs), max(xs) + 1) for y in range(min(ys), max(ys) + 1)]

    def on_boundary(p):
        n = len(verts)
        for i in range(n):
            a, b = verts[i], verts[(i + 1) % n]
            cr = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
            if cr == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and \
                    min(a[1], b[1]) <= p[1] <= max(a[1], b[1]):
                return True
        return False
    bpts = [p for p in allpts if on_boundary(p)]
    Iu = np.array([torus_means(cv, x, bpts) for _, x in unb])        # [comp, m]
    Ih = np.array([torus_means(cv, x, bpts) for x in holes])
    M = len(unb)
    J = np.array([Iu[(k + 1) % M] - Iu[k] for k in range(M)])        # jumps [tentacle, m]
    # side of each tentacle from its direction (between consecutive comps)
    angs = [a for a, _ in unb]
    tdir = [np.angle(np.exp(1j * angs[k]) + np.exp(1j * angs[(k + 1) % M])) for k in range(M)]
    normals = []
    nv = len(verts)
    for i in range(nv):
        a, b = np.array(verts[i], float), np.array(verts[(i + 1) % nv], float)
        e = b - a
        nn = np.array([e[1], -e[0]])
        c = np.mean(np.array(verts, float), 0)
        if nn @ (a - c) < 0:
            nn = -nn
        normals.append(np.arctan2(nn[1], nn[0]))
    side = [int(np.argmin([abs(np.angle(np.exp(1j * (t - nm)))) for nm in normals])) for t in tdir]
    eps = np.array([1.0 if s % 2 == 0 else -1.0 for s in side])
    c, *_ = np.linalg.lstsq(J, eps, rcond=None)
    resid = np.abs(J @ c - eps).max()
    # normalised third-kind differential: subtract A-periods with the RAW
    # (unflipped) period matrix, same B-cycle orientation as the torus means
    ints = cv.interior
    x0 = unb[0][1]
    OA = np.array([_aper(cv, h, ints) for h in holes])
    OB = np.array([2j * np.pi * (torus_means(cv, h, ints) - torus_means(cv, x0, ints)) for h in holes])
    Braw = OB @ np.linalg.inv(OA)
    OAb = np.array([_aper(cv, h, bpts) for h in holes])
    BO = 2j * np.pi * ((Ih - Iu[0]) @ c)
    u = (BO - Braw @ (OAb @ c)) / (2j * np.pi)
    # calibrated on configuration A (2x4): with eps = +1 on even-indexed sides
    # in the order below, velocity per two sizes = +Re u(D)
    v = sign * u.real
    return v % 1.0, dict(n_tentacles=M, sides=side, residual_fit=resid,
                         imag_part=float(np.abs(u.imag).max()))


def _aper(cv, c, ms, N=256):
    phis, r1, r2, sz, sw = cv.oval(c, N)
    z, w = sz * np.exp(r1), sw * np.exp(r2)
    k = np.fft.fftfreq(N, 1.0 / N)
    dz = z * np.real(np.fft.ifft(1j * k * np.fft.fft(r1)))
    Pw = cv.Pw(z, w)
    return np.array([np.mean(z ** a * w ** b / (z * w * Pw) * dz) * 2 * np.pi for (a, b) in ms]).real


def abel_infinity_map(cv, holes, comp):
    """Real g x M matrix L with Re u(sum_k eps_k p_k) = L @ eps for any eps
    with sum 0, p_k the point at infinity at tentacle k (cyclic order of the
    unbounded components in `comp`).  Same construction and orientation as
    velocity(): velocity = (L @ eps_alt) % 1."""
    bnd, unb = comp
    verts = cv.verts
    xs = [p[0] for p in cv.mon]; ys = [p[1] for p in cv.mon]
    allpts = [(x, y) for x in range(min(xs), max(xs) + 1) for y in range(min(ys), max(ys) + 1)]

    def on_boundary(p):
        n = len(verts)
        for i in range(n):
            a, b = verts[i], verts[(i + 1) % n]
            cr = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
            if cr == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and \
                    min(a[1], b[1]) <= p[1] <= max(a[1], b[1]):
                return True
        return False
    bpts = [p for p in allpts if on_boundary(p)]
    Iu = np.array([torus_means(cv, x, bpts) for _, x in unb])
    Ih = np.array([torus_means(cv, x, bpts) for x in holes])
    M = len(unb)
    J = np.array([Iu[(k + 1) % M] - Iu[k] for k in range(M)])
    Jp = np.linalg.pinv(J)                                   # c = Jp @ eps
    ints = cv.interior
    x0 = unb[0][1]
    OA = np.array([_aper(cv, h, ints) for h in holes])
    OB = np.array([2j * np.pi * (torus_means(cv, h, ints) - torus_means(cv, x0, ints)) for h in holes])
    Braw = OB @ np.linalg.inv(OA)
    OAb = np.array([_aper(cv, h, bpts) for h in holes])
    L = ((Ih - Iu[0]) - Braw @ OAb / (2j * np.pi)) @ Jp
    return L.real, float(np.abs(L.imag).max())


def oval_divisor_images(cv, holes, kfun, white_indices, N=512):
    """Kenyon-Okounkov divisors on the compact ovals for the given white
    vertices (rows of kfun's matrix), and their Abel images relative to a
    fixed reference point on each oval (phi = 0), as real g-vectors:
        S_w = sum_j  int_{oval j, phi=0}^{P_j(w)} omega-hat.
    Differences S_w - S_w' are base-point free (Kenyon-Okounkov: they equal
    discrete-Abel-map differences)."""
    ints = cv.interior
    OA = np.array([_aper(cv, h, ints) for h in holes])
    OAinv = np.linalg.inv(OA)
    k = np.fft.fftfreq(N, 1.0 / N)
    out = {w: np.zeros(cv.g) for w in white_indices}
    info = {w: [] for w in white_indices}
    for jh, c in enumerate(holes):
        phis, r1, r2, sz, sw = cv.oval(c, N)
        z, w_ = sz * np.exp(r1), sw * np.exp(r2)
        dz = z * np.real(np.fft.ifft(1j * k * np.fft.fft(r1)))
        Pw = cv.Pw(z, w_)
        f = np.array([z ** a * w_ ** b / (z * w_ * Pw) * dz for (a, b) in ints]).real   # [form, phi]
        # cumulative integral by spectral antiderivative + linear part
        F = np.zeros_like(f)
        for i in range(len(ints)):
            fh = np.fft.fft(f[i]); mean = fh[0].real / N
            g = fh.copy(); g[0] = 0
            with np.errstate(divide='ignore', invalid='ignore'):
                anti = np.where(k != 0, g / (1j * k), 0)
            Fi = np.real(np.fft.ifft(anti))
            F[i] = Fi - Fi[0] + mean * phis
        Fn = (F.T @ OAinv)                      # [phi, normalised component]
        for wi in white_indices:
            vals = []
            for p in range(N):
                Kp = kfun(z[p], w_[p])
                n = Kp.shape[0]
                col = []
                for b in range(n):
                    Mm = np.delete(np.delete(Kp, wi, 0), b, 1)
                    col.append(np.linalg.det(Mm))
                vals.append(np.linalg.norm(col))
            vals = np.array(vals)
            p = int(np.argmin(vals))
            # parabolic refinement of the minimum position
            y0, y1, y2 = vals[(p - 1) % N], vals[p], vals[(p + 1) % N]
            den = (y0 - 2 * y1 + y2)
            dp = 0.5 * (y0 - y2) / den if den != 0 else 0.0
            img = Fn[p] + dp * (Fn[(p + 1) % N] - Fn[(p - 1) % N]) / 2
            out[wi] += img
            info[wi].append((jh, p + dp, vals[p] / np.median(vals)))
    return out, info
