# The threshold for all shapes: what is proved, what is a plan
**Update:** the plan at the end is carried out in THRESHOLD_PROOF.md (Theorem GG, candidate).
Read only inside the project. Notation: ONEGAS_ALL.md, ONEGAS_PROOF.md, POSITIVE.md, THRESHOLD.md. The hexagon has any three sides.
**(S0)** marginal shape: F has three local maxima on O, the lowest one, at th, has the value 0 (nondegenerate), the other two are positive. **Window:** half-widths N a^{(N)} with a^{(N)} -> a (S0) and F(th) >= -C log N (F with the half-widths themselves).

## Proved (candidate proofs)
**Lemma 17 (the only place where the margin is lost).** Assume (S0). Let T be the boundary point of the gas region G whose double critical point is th. Then T lies on the line {x.l'(th) = 0}, the boundary point of th+1 is -T, and Lemma 14 holds with strict inequality for every path between boundary points, except for the segment between T and -T in one of its two directions, where there is equality.
*Proof.* T satisfies F'(th)+T.l'(th) = 0 and F'(th) = 0. As F(u+1) = -F(u), the point of th+1 is -T.
 The zeros of F are now th, th+1 (double) and z, z+1 (simple): still two pairs {u,u+1}, so steps 2-4 of Lemma 14 (only one pair fits) go through and give the inequality. Equality as in A1 of ONEGAS_PROOF.md. If a' = a or b' = b: x = y. Otherwise V_a = V_{b'} wherever V_a >= V_{b'}.
  (i) If this holds on an interval, th_a and th_{b'} are the same support point mod 1 and F = F' = 0 there; so th_a = th, th_{b'} = th+1 (or exchanged). The direction is the one with support point th, and th_a stays constant.
  (ii) Otherwise there is a point p* in the limit of short and long points, and all zeros of F are on one level of F_{p*} that consists of the four points a, b' and the two ends of an arc. The ends are a pair at distance 1, so a, b' are the other pair.
   A critical point pair {u,u+1} with F(u) = 0 has F'(u)+p*.l'(u) = 0 = -F'(u)+p*.l'(u), so F'(u) = 0: a = th, b' = th+1 and p*.l'(th) = 0. The level is p*.l(th) = p*.l(z). On this line th is an extremum of the unimodal function p*.l, and z != th mod 1; so p* = 0.
  In both cases the parts of the path on which V_a, V_{b'} grow at the full rate are straight with constant critical points th, th+1. So the path is the segment through 0 from the boundary point of th to that of th+1 (or back). QED
 *Check* (critical_segment.out; six shapes tuned to F(th) = 0, tau = .3, .6, .9): T+(-T) = 0 to 1e-11; the pair (th,th+1) gives 0 up to the grid error of th (at most 3.5e-5), the reversed pair -.5 to -3.9; the best of all other chords is negative in all six cases (-3.4e-4 to -3.3e-3, close to the critical pair).
  In a first run one chord showed +3e-4. It leaves the gas region near its end; 9 test points had missed this, 100 points show it.
**Meaning.** The critical event is one path along the segment from T to -T, i.e. through the neck. In the isosceles case it is perpendicular to the line joining the two gas centres.

**Lemma 18 (loop and determinant for all sides).** In the window, let gamma be the curve of steepest ascent of F from th, together with its mirror image. It ends at a pole q of the outer oval, and |G| = e^{-2F} has its only maximum on gamma at th, nondegenerate of size N. With M_L defined on gamma, D_L(x) >= 1-o(1) for real L in compact sets and x in compact subsets of [0,infinity), and all numerators in S*_L are <= N^{C'}.
*Proof.* At x = 0 all six critical points of F are on O. So the ascending curve meets no critical point: it runs into the outer oval, or directly, to a pole with F = +infinity.
 Near th the curve is vertical. As in Lemma 8, with |f(u-u')| <= C|u-u'| near th: the j-fold absolute integral is <= e^{-2F(th)j}K^{j^2}N^{-j^2/2}G(j+1) from the part near th, and the rest of gamma has |G| <= e^{-cN}. For j <= J: W_j = weight(j)(1+o(1)) > 0 by Laplace's method and Lemma 7 (c). For J < j <= eps'N the bound above is <= N^{-j}.
 For j > eps'N: M_L has an analytic kernel, so its singular values are <= N^{C}e^{-cn} and the j-th coefficient is <= N^{Cj}e^{-cj^2/3} (Weyl). QED  *This replaces Lemma 8, which needed nearly equal sides.*
 *Check* (ascent.out): 8 shapes, all sides different. The curve ends at q_3 every time, Re u stays in the cell and moves by at most .06; W_1, W_2, W_3 > 0.

## Not proved: Theorems CC and DD for all sides in the window
**Reduction.** Suppose a one-gas approximate inverse P0 (as in ONEGAS_PROOF.md) is arranged such that K P0 = 1+E_s+U V, where E_s is exponentially small in the weight phi, and U V is the critical part: U, V go through L^2(gamma), the row factor is the wave with zeta on gamma, the column factor the eta integral on gamma+1 with S and G. Then
   K^{-1} = [P0 - P0 U (1+VU)^{-1} V] (1+small),
 VU is a sum over the rows that cross the segment [T,-T]; by telescoping and a shift of the contours at both ends (Lemma 11) VU = M+O(e^{-kappa N}). The bracket is then P0 with S replaced by S*: the dressed formula. Lemma 18 gives the bound of (1+M)^{-1}.
 **Missing:** the construction of P0 near the segment. In ONEGAS_PROOF.md the gas columns are cut off and the elements set to 0 inside G; near the segment this is not allowed, because phi is not strict there (Lemma 17). The critical waves have to be carried along a tube around the segment. By Lemma 17 nothing else has to be changed.
**Evidence for all sides:** the law in pinch4.out (registered; all six shapes there have three different sides, errors 1.7e-6 to 1.8e-4) and the inverse in dressed_scan.out ((11,9,7), (24,22,17), errors 4e-10 to 2e-12).
