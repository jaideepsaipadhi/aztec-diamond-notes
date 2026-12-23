# Equation (100) for heights d proportional to N. Registered before macro.py was run
**CORRECTION to bn45.md first.** The gas noise there was divided out with a reference hexagon of side 40, using the formula to be tested. For hexagons with l_1 even (same parity as the reference) the test is circular: a wrong shift or scale passes too (control: shift +.05 or scale x1.1 at N=28 "agree" to 4 digits). Only odd l_1 is a real test: N=29, tau=.5, t=.1: neighbour ratios 1.501e-10 and 8.100e-02, predicted the same; with the wrong shift or scale they disagree and masses become negative.
So of the numbers in bn45.md only (39,36,36) and the shapes with odd l_1 count. All of the second test (8 of 8) has even l_1 and says nothing about F_1, F_2; its check of E H does not use the reference and stands.
## Now without a reference
hbar = height averaged over the window W = faces with max|x_i| <= eps N. G(l) = log E exp(l (hbar - l_1/2)), l_1 = N (regular hexagon).
**Heuristic.** Tilting by e^{l d} multiplies the double cover kernel by exp(-(l/2)(eta-zeta)) (theta function with characteristics). For l = lam N the action N log|R(u)| is replaced by N(log|R(u)| - (lam/2) Re u): a holomorphic differential is added to omega. As long as the window stays in the gas region of the tilted action, i.e.
 (T) d/du(log|R|+x.l) +- lam/2 has six zeros on the inner oval for all x in W,
the estimates of Theorem H should persist. Hence
**Prediction.** (a) For |lam| < lam_c(eps) = largest lam with (T):  G(lam N) = log [ sum_d e^{l d - (2 pi/tau)(d+t)^2} / sum_d e^{-(2 pi/tau)(d+t)^2} ] + r_N(lam), d in Z - N/2, with r_N bounded as N -> infinity (gas noise of the average: about lam^2 N^2 Var/2, Var ~ 1/N^2).
 In terms of (100): F_2(d') = -(2 pi/tau) d'^2 and F_1(d') = -(4 pi t/tau) d' EXACTLY for |d'| < tau lam_c/(4 pi), not only to second order at 0.
(b) r_N is even in lam up to O(1/N): no term linear in lam that grows with N. Control: with t replaced by t+.05 the remainder grows linearly in N, slope lam*.05.
(c) For lam well above lam_c the remainder grows like N^2.
**Test.** tau=.3, .5; t=.1; eps=1/6; N=12, 18, 24, 30. Pass for (a): |r_30 - r_24| < |r_24 - r_18| or < .02 for the lam < .8 lam_c; and |r_30| < .1 N lam.
