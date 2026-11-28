"""
Berggren-Nicoletti's own frame (arXiv:2502.07241 Sec. 2.1).

Weights alpha[j][i], beta[j][i], gamma[j][i], i < l (horizontal period),
j < k (vertical period); the fourth edge at each white vertex is the -1
(Kasteleyn sign, weight 1).  White w_{a,b} is joined to
    b_{a,b}       (gamma),   b_{a,b+1}   (alpha),
    b_{a+1,b+1}   (beta),    b_{a+1,b}   (-1),
with i = a mod l, j = b mod k.

* bn_K(z, w): the torus Kasteleyn matrix K_G1 (rows white, cols black); z
  marks crossing the horizontal (a) boundary, w the vertical (b) one.
* sampler_weights(...): the same weights written into the sampler's diagonal
  coordinates (u, v) = (a + b, b - a), on an M x M rectangular superlattice
  with M = 2 lcm(k, l), the smallest rectangular lattice inside BN's.
"""
from math import gcd

import numpy as np


def bn_K(z, w, al, be, ga, k, l):
    n = k * l
    idx = lambda i, j: (i % l) * k + (j % k)
    K = np.zeros((n, n), complex)
    for i in range(l):
        for j in range(k):
            r = idx(i, j)
            K[r, idx(i, j)] += ga[j][i]
            K[r, idx(i, j + 1)] += al[j][i] * (w if j + 1 == k else 1)
            K[r, idx(i + 1, j + 1)] += be[j][i] * (z if i + 1 == l else 1) * (w if j + 1 == k else 1)
            K[r, idx(i + 1, j)] += -1.0 * (z if i + 1 == l else 1)
    return K


def sampler_weights(al, be, ga, k, l):
    M = 2 * (k * l // gcd(k, l))
    WU = np.zeros((M, M)); WV = np.zeros((M, M))
    for u in range(M):
        for v in range(M):
            if (u + v) % 2 == 0:          # (u,v) black b_{a,b}: a=(u-v)/2, b=(u+v)/2
                a, b = (u - v) // 2, (u + v) // 2
                WU[u, v] = ga[b % k][a % l]          # u-edge to w_{a,b}
                WV[u, v] = 1.0                       # v-edge to (u,v+1) = w_{a-1,b}: the -1 edge
            else:                         # (u,v) white w_{a,b}: a=(u-1-v)/2, b=(u-1+v)/2
                a, b = (u - 1 - v) // 2, (u - 1 + v) // 2
                WU[u, v] = be[b % k][a % l]          # u-edge to b_{a+1,b+1}
                WV[u, v] = al[b % k][a % l]          # v-edge to b_{a,b+1}
    return WU, WV


def johansson_bn(a):
    """BN Sec. 4.6 weights (their specialisation of CJ16)."""
    al = [[1 / a, a], [a, 1 / a]]          # al[j][i]: alpha_{j+1,i+1}
    be = [[1 / a, a], [a, 1 / a]]
    ga = [[1.0, 1.0], [1.0, 1.0]]
    return al, be, ga
