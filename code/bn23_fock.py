"""Fit-free test: translating the weights by tau changes the BN shift by the
discrete Abel map of the base FACE, d(f0 + tau) - d(f0) (Berggren-Borodin
Sec. 5.4 rules: crossing train-track T from its left to its right adds u(a_T);
tracks are oriented with black vertices on the right)."""
import numpy as np
L = np.load('bn23_L.npy')
A = {0: 0, 2: 1, 4: 9, 1: 4, 3: 6, 5: 5}          # A-line label mod 6 -> tentacle
B = {0: 2, 2: 3, 1: 8, 3: 7}                      # B-line label mod 4 -> tentacle
ea = lambda c: np.eye(10)[A[c % 6]]
eb = lambda c: np.eye(10)[B[c % 4]]
s = lambda u, v: 1 if (u + v) % 2 == 0 else -1     # +1 at black corners


def step(u, v, du, dv):
    """divisor change moving from face (u,v) to face (u+du, v+dv), |du|+|dv|=1."""
    if (du, dv) == (1, 0):
        x = (u + 1, v); return s(*x) * ea(u - v) - s(*x) * eb(u + 1 + v)
    if (du, dv) == (0, 1):
        x = (u, v + 1); return s(*x) * ea(u - v - 1) - s(*x) * eb(u + v + 1)
    if (du, dv) == (-1, 0):
        return -step(u - 1, v, 1, 0)
    if (du, dv) == (0, -1):
        return -step(u, v - 1, 0, 1)


def path(u, v, tu, tv):
    D = np.zeros(10)
    for _ in range(abs(tu)):
        d = 1 if tu > 0 else -1; D += step(u, v, d, 0); u += d
    for _ in range(abs(tv)):
        d = 1 if tv > 0 else -1; D += step(u, v, 0, d); v += d
    return D


if __name__ == "__main__":
    Tm = {(int(r[0]), int(r[1])): r[2:] for r in np.load('bn23_T.npy')}
    bn2diag = lambda a, b: (a + b, b - a)
    # path-independence sanity: u-then-v vs v-then-u
    D1 = path(0, 0, 3, -1); D2 = np.zeros(10); u, v = 0, 0
    for _ in range(1): D2 += step(u, v, 0, -1); v -= 1
    for _ in range(3): D2 += step(u, v, 1, 0); u += 1
    print('path independence (Abel images):', np.round((L @ (D1 - D2)) % 1, 6))
    print('full BN periods give 0:', np.round((L @ path(0, 0, *bn2diag(3, 0))) % 1, 6), np.round((L @ path(0, 0, *bn2diag(0, 2))) % 1, 6))
    rows = []
    for u0 in range(12):
        for v0 in range(12):
            for sgn in (1, -1):
                for tsg in (1, -1):
                    err = []
                    for (a, b), T in Tm.items():
                        tu, tv = bn2diag(tsg * a, tsg * b)
                        pred = (sgn * (L @ path(u0, v0, tu, tv))) % 1
                        err.append(np.abs(((T - pred) + .5) % 1 - .5))
                    err = np.array(err)
                    rows.append((err.max(), np.sqrt((err ** 2).mean()), (u0, v0), sgn, tsg))
    rows.sort(key=lambda r: r[1])
    for r in rows[:8]:
        print('rms %.4f  max %.4f' % (r[1], r[0]), 'face', r[2], 'sign', r[3], 'tau sign', r[4])
    print('hypotheses', len(rows))
