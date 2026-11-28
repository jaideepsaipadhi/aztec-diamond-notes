"""
bn_tool: the data of Berggren-Nicoletti Theorem 1.2 (arXiv:2502.07241) for any
doubly periodic Aztec diamond weights.

    from bn_tool import theorem12
    out = theorem12(WU, WV)          # WU, WV: mu x mv arrays (mu, mv even)

Weights follow periodic_dimer.py: in diagonal coordinates the u-edge
(u,v)-(u+1,v) has weight WU[u % mu][v % mv] and the v-edge (u,v)-(u,v+1)
has weight WV[u % mu][v % mv].

Returns
    genus         number of gas facets = bounded amoeba holes
    holes         a point in each hole, ordered by its Ronkin gradient
    gradients     the interior lattice point each hole corresponds to (this is
                  the facet's height slope up to a fixed linear map)
    B             period matrix (purely imaginary); the scale matrix of
                  Theorem 1.2 is -B^{-1}
    velocity      Re u(D): the shift advances by this every `period` sizes
    period        2 x (points at infinity per side of the Newton polygon)
    checks        |B - B^T|, |Re B|, min eigenvalue of Im B, |Im u(D)|

NOT returned: the absolute shift constant.  It depends on how the weights
line up with the diamond (colour class at 2x4, n mod 4 at 4x4) in a way that
is measured but not derived; see NOTES 7.2 and 8.2.  For 2 x L weights,
bn_calc.py gives the constant for the one class in which it is validated.

Validation (NOTES 8, 8.1, 8.2):
    2x2  genus 1   Im B = 0.77273766 (= K'/K, k^2 = 1 - a^4), his Cor. 4.17
    2x4  genus 3   B and velocity identical to the hyperelliptic route; velocity
                   matches simulated diamonds
    4x4  genus 5   B symmetric to 1e-13; velocity matches simulated diamonds on
                   two facets to 0.002-0.004, two smaller ones to 0.03-0.05
"""
import numpy as np

from gen_curve import (Curve, complement, ronkin_grad, true_holes,
                       unbounded_reps, velocity)


def theorem12(WU, WV, rlim=7.0, grid=161, nth=541):
    WU = np.asarray(WU, float); WV = np.asarray(WV, float)
    mu, mv = WU.shape
    if mu % 2 or mv % 2:
        raise ValueError("both periods must be even (bipartite torus)")
    cv = Curve(WU.tolist(), WV.tolist(), mu, mv)
    holes = true_holes(cv, complement(cv, rlim=rlim, n=grid, nth=nth)[0])
    if len(holes) != cv.g:
        raise RuntimeError(f"found {len(holes)} of {cv.g} holes: widen rlim or refine grid")
    grads = [tuple(int(round(x)) for x in ronkin_grad(cv, h)) for h in holes]
    B, _, _ = cv.period_matrix(holes)
    sides, reps = unbounded_reps(cv)
    unb = [(float(np.arctan2(x[1], x[0])), x) for _, x in reps]
    v, info = velocity(cv, holes=holes, comp=(holes, unb))
    per_side = max(len(s['taus']) for s in sides)
    return dict(
        genus=cv.g, holes=holes, gradients=grads, B=B, velocity=v,
        period=2 * per_side,
        checks=dict(asym=float(np.abs(B - B.T).max()),
                    real_part=float(np.abs(B.real).max()),
                    min_eig_ImB=float(np.linalg.eigvalsh(B.imag).min()),
                    imag_uD=info['imag_part'], residue_fit=float(info['residual_fit'])))


if __name__ == "__main__":
    import sys
    np.set_printoptions(precision=6, suppress=True, linewidth=120)
    for f in (sys.argv[1:] or ["g3_best_weights.npy", "g44_weights.npy"]):
        W = np.load(f)
        o = theorem12(W[0], W[1])
        print(f"{f}: genus {o['genus']}, gradients {o['gradients']}")
        print("  Im B =\n", o["B"].imag)
        print(f"  velocity per {o['period']} sizes =", o["velocity"])
        print("  checks:", o["checks"])
