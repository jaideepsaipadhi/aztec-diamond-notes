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

## Result of the first test: FAILED
eps=1/6, all lam: remainder grows like N^2 (tau=.3, .4 lam_c: 86, 249, 546, 933 for N=12...30). Two reasons.
 1. Offset. The strands crossing the line n_3=c number l_1-|c|, so the centre of hbar is l_1/2 - avg|f_3|/2, not l_1/2 (mean drifted by -.038 N).
 2. Condition (T) is not enough. The force on the window can lift the window by a local step in the gas. By line tension this is favourable for lam > lam_r = sum over the sides s of the window of max_u l(u).s (u on the inner oval). At eps=1/6 lam_r is about 1.7 (tau=.3), 7 times smaller than lam_c. All values of lam in the test were above it.
## Second test, registered before the run (macro2.py)
Same prediction with the offset and |lam| < lam_max = min(lam_c, lam_r). tau=.3, eps=.5, N=16, 24, 32, 40 and tau=.5, eps=.4, N=20, 30, 40; t=.1. lam/lam_max = +-.2, +-.5, +-.8, and 1.6 as control.
Pass: for |lam| <= .8 lam_max (i) between the two largest N the remainder changes by less than 10% or .02; (ii) its odd part at the largest N is below .02 (with t+.05: .05 lam N, i.e. about 8 at the largest lam); (iii) at 1.6 the remainder grows at least 1.5 times between the last two N.

## Result of the second test: FAILED as registered, with an identified reason
Double precision was not enough (negative determinants); repeated in quadruple precision (qdet.c, macro3.py). Even part of the remainder bounded (tau=.5: .264, .279, .289, .289 for N=20...50; tau=.3: .546, .572 for N=16, 24), growth above lam_max: condition (i) and (iii) met where the arithmetic is valid. Quadruple precision fails at tau=.3, N>=32 and tau=.5, N=60 (signs).
Condition (ii) FAILS: the odd part is c lam N with a constant c = .065 (tau=.3), .0913 (tau=.5): the heights of the gas region, averaged over a window, lie on Z-l_1/2+c, not Z-l_1/2.
## The constant c. Third test, registered before macro4.py was run
Found from cgas.out (20 values, window with slightly unequal numbers of the three classes of faces, agreement 1-5%):
 c(t) = t - s(t),  s(t) = tau sum_{n>=1} sin(6 pi n t)/sinh(3 pi n tau) = (tau/2 pi) * average over r=0,1,2 of (log theta_4)'(t+r/3 | i tau).
 s has period 1/3 (translation of the weights by a face), t has not.
So with d = average height of the gas region minus its limit shape value: d in Z - l_1/2 + c(t), and
 **log Z_{N,d} = A_N - (2 pi/tau)(d + s(t))^2,** i.e. F_1'(0) = -(4 pi/tau) s(t) in this normalisation; in terms of the integer label k = d-c it is t, as before.
Test (macro4.py): window with equal weight of the three classes, arithmetic of 300 bits. tau=.3, eps=.5, N=16, 24, 33, 40; tau=.5, eps=.4, N=30, 45, 60; t=.1 and .23. lam = +-.2, +-.5, +-.8 lam_max.
Pass: all determinants positive; |mean - (c + DG mean)| < 1e-4 at the two largest N; |odd part of the remainder after subtracting c lam N| < .02; even part changes by < 10% between the last two N.

## Third test: FAILED at the first series (tau=.3, N=16, 24): the formula for c is wrong
mean-DG-c = -2.46e-3 at both sizes, odd remainder up to -.22. The arithmetic is right (300 bits, all determinants positive).
Accurate values (cgas2.out; t=k/24, tau=.3, .4, .5) give the Fourier coefficients 2, -2, 2 times tau e^{-3 pi n tau}: a sign (-1)^{n+1} was missing.
 **s(t) = tau sum_{n>=1} (-1)^{n+1} sin(6 pi n t)/sinh(3 pi n tau) = -(tau/6 pi) d/dt log theta_3(3t | 3 i tau).**
## Fourth test, registered before the run
Same program and criteria with this s; new values t=.07, .23 and tau=.35, .45 besides the old ones. Additional requirement: |mean-DG-c| < 1e-6 at the largest N of every series.

## Fourth test: 6 of 6 series pass (macro4.out)
* mean of the window height minus (c + DG mean): below 1.1e-10 at the largest N of every series.
* odd part of the remainder at most .015 and falling with N; even part converges, and is quadratic in lam to 3 digits (.5933 : .2318 : .0371 at .8, .5, .2; purely quadratic .5933 : .2318 : .0371): this is the variance of the gas noise. No term of order 4 of size N^2 (d/N)^4 is seen.
* d up to 3.9 at N=40, i.e. d/N up to .097.
* Control (macro_control.out): for odd N the means detect a change of the shift by .001 or of the scale by .1%; for even N they do not (the mass is on one point). So the evidence for shift and scale comes from odd N and from the dependence on lam.
**Status.** (100) with F_2(d') = -(2 pi/tau)d'^2, F_1(d') = -(4 pi/tau) s(t) d' exactly, |d'| < tau lam_max/(4 pi): numerical, with a heuristic derivation. At fixed d it follows from Theorem H (candidate proof), except for the formula of c(t), which was found numerically.
 Record of this file: three registered tests failed (offset and rigidity; constant c not foreseen; sign in the formula for c), the fourth passed.
