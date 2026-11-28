"""
Exact full-plane gas Gibbs measure for the (2,4)-periodic model, one per bounded
amoeba hole, and exact local height-difference laws -- the genus-3 version of
gasinv2.py / gas_fluct2.py.

K^{-1} on the plane is the Fourier coefficient of K(z,w)^{-1} on the torus
|z| = e^{r1}, |w| = e^{r2} with (r1, r2) inside the hole.  Validated by
K K^{-1} = I on the plane before anything is computed with it.
"""
import numpy as np
import g3_sample as GS

MU, MV = 2, 4
B_REP = [(u, v) for u in range(MU) for v in range(MV) if (u + v) % 2 == 0]
W_REP = [(u, v) for u in range(MU) for v in range(MV) if (u + v) % 2 == 1]
BI = {c: k for k, c in enumerate(B_REP)}
WI = {c: k for k, c in enumerate(W_REP)}


def kentry(b, w, wu, wv):
    """Plane Kasteleyn entry K(b, w) for absolute vertices b (black), w (white)."""
    du, dv = w[0] - b[0], w[1] - b[1]
    if abs(du) + abs(dv) != 1:
        return 0j
    if du:
        return wu[min(b[0], w[0]) % MU][b[1] % MV] * 1.0
    return wv[b[0] % MU][min(b[1], w[1]) % MV] * 1j


def ktorus(z, w, wu, wv):
    K = np.zeros((4, 4), complex)
    for (u, v) in B_REP:
        for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            uu, vv = u + du, v + dv
            cu, cv = uu % MU, vv % MV
            mx, my = (uu - cu) // MU, (vv - cv) // MV
            K[BI[(u, v)], WI[(cu, cv)]] += kentry((u, v), (uu, vv), wu, wv) * z ** mx * w ** my
    return K


class Gas:
    def __init__(self, r1, r2, wu=None, wv=None, N=128):
        self.wu = GS.WU if wu is None else wu
        self.wv = GS.WV if wv is None else wv
        a = 2 * np.pi * np.arange(N) / N
        Kinv = np.zeros((N, N, 4, 4), complex)
        for i, al in enumerate(a):
            for j, be in enumerate(a):
                Kinv[i, j] = np.linalg.inv(ktorus(np.exp(r1 + 1j * al), np.exp(r2 + 1j * be),
                                                  self.wu, self.wv))
        # coefficient of z^X w^Y:  c_{X,Y} = mean over grid of f * z^{-X} w^{-Y}
        F = np.fft.fft2(Kinv, axes=(0, 1)) / N ** 2            # gives sum f e^{-i(X al + Y be)}
        self.N, self.r1, self.r2 = N, r1, r2
        self.C = F                                              # index [X mod N, Y mod N]

    def kinv(self, w, b):
        """Plane K^{-1}(w, b): rows white, cols black."""
        cw = (w[0] // MU, w[1] // MV); cb = (b[0] // MU, b[1] // MV)
        wr = (w[0] % MU, w[1] % MV); br = (b[0] % MU, b[1] % MV)
        X, Y = cw[0] - cb[0], cw[1] - cb[1]
        # G(w@k, b@0) = coefficient of z^{-k} w^{-l} in K(z,w)^{-1}[w, b]
        c = self.C[(-X) % self.N, (-Y) % self.N][WI[wr], BI[br]]
        return c * np.exp(X * self.r1 + Y * self.r2)

    def check(self):
        """sum_w K(b, w) K^{-1}(w, b') = delta  on the plane."""
        err = 0
        for b in [(0, 0), (1, 1), (2, 2), (3, 1)]:
            for b2 in [(0, 0), (1, 1), (4, 2), (1, 3), (-2, 2)]:
                s = 0
                for du, dv in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    w = (b[0] + du, b[1] + dv)
                    s += kentry(b, w, self.wu, self.wv) * self.kinv(w, b2)
                err = max(err, abs(s - (1.0 if b == b2 else 0.0)))
        return err


if __name__ == "__main__":
    for (r1, r2) in [(-0.55, 0.01), (0.59, 0.01), (1.74, 0.01)]:
        g = Gas(r1, r2, N=64)
        print(r1, r2, "identity error", g.check())


def path_edges(f0, L, axis):
    """Edges crossed by the straight dual path from face f0 (lower-left corner)
    L steps in +x (axis 0) or +y (axis 1); returns (black, white, sign)."""
    x0, y0 = f0
    out = []
    for t in range(1, L + 1):
        if axis == 0:
            p, q = (x0 + t, y0), (x0 + t, y0 + 1)          # v-edge; right side = p
            right = p
        else:
            p, q = (x0, y0 + t), (x0 + 1, y0 + t)          # u-edge; right side = q
            right = q
        b, w = (p, q) if (p[0] + p[1]) % 2 == 0 else (q, p)
        s = 1 if (right[0] + right[1]) % 2 == 1 else -1
        out.append((b, w, s))
    return out


def diff_pmf(g, f0, L, axis):
    E = path_edges(f0, L, axis)
    r = len(E)
    A = np.zeros((r, r), complex)
    for i, (bi, wi, si) in enumerate(E):
        k = kentry(bi, wi, g.wu, g.wv)
        for j, (bj, wj, sj) in enumerate(E):
            A[i, j] = k * g.kinv(wi, bj)
    s = np.array([e[2] for e in E])
    M = 4 * r + 8
    th = 2 * np.pi * np.arange(M) / M
    phi = np.array([np.linalg.det(np.eye(r) + np.diag(np.exp(1j * t * s) - 1) @ A) for t in th])
    p = np.real(np.fft.fft(phi)) / M          # p[n] = P(N = n), n mod M
    n = np.arange(M); n[n > M // 2] -= M
    o = np.argsort(n)
    return n[o], p[o]
