# Genus 2 test of Theorem JJ, registered before the run
Generic 2x3-periodic weights code/bn23_t20_weights.npy, Im B = [[.7095,.1968],[.1968,.6920]], two gas regions near +-(n/4,n/4). h_1, h_2 = heights averaged over 12x12 boxes (one full period) there. n = 60, 84.
G(l) = log E exp(l.h) for l = 2 pi (Im B)^{-1} delta n, delta in {0,+-.01,+-.02}^2 (25 points), exact determinants, 200 bits.
Prediction: G(l) = c.l + (v_1 l_1^2 + v_2 l_2^2)/2 + log of the generating function of the discrete Gaussian exp(-pi (k-e)(Im B)^{-1}(k-e)), k in Z^2. Unknown: c, e (2+2 numbers), noise v_1, v_2 >= 0 of the averages. Im B is not fitted.
 The diagonal of Im B is partly hidden by v, the off-diagonal entry is not (the noise of distant boxes is independent).
Pass: rms residual < .01 at both n; v_1, v_2 between 0 and .02; with the off-diagonal entry free its fitted value is within 2% of .1968. Control: off-diagonal entry 0 must give a residual at least 20 times larger.

## Result of the first test: FAILED (rms .12 and .55; off-diagonal entry .185 and .169 instead of .197; negative noise)
Reason found afterwards (genus2_range.py): the box of side 12 is lifted off the gas for |l| > 12.0-12.3 (line tension, widths of the holes of the amoeba about .5 in each direction); the test used |l_i| up to 15 (n=60) and 21 (n=84). The gas regions are also small: half-widths .06-.08 n (code/scan600.txt), centres (.24,.24)n and -(.23,.21)n.
## Second test, registered before the run (genus2_macro2.py)
Box 12x12 at these centres, n = 108, 132, l in {(+-4,0),(0,+-4),(+-8,0),(0,+-8),(+-4,+-4),(+-8,+-8)}: |l| <= .67 of the bound. Heights reached: about 1. So this tests the coupling of two gas regions, NOT heights proportional to n.
Pass at n=132: off-diagonal entry, fitted freely, within 5% of .1968 and closer than at n=108; rms residual with the theoretical matrix < .02 and at least 20 times smaller than with entry 0.

## Result of the second test (genus2_macro2.out): two of three requirements met
| n | off-diagonal entry, free fit (theory .19684) | rms, theoretical matrix | rms, entry 0 |
|---|---|---|---|
| 108 | .19743 (.3%) | .0207 | 1.12 |
| 132 | .19564 (.6%) | .0108 | 1.06 |
Met at n=132: within 5%; rms < .02 and 98 times smaller than with entry 0. NOT met: "closer than at n=108" (.6% against .3%). Both deviations are small compared with the rms, which halves; I would not read a trend into two numbers, but the requirement as registered failed.
Side check, not registered: the fitted shift moves by (.0985, .0960) from n=108 to 132; the velocity of Theorem 1.2 gives (.0926, .0922).
Conclusion: the coupling of the two gas regions is as predicted for heights of about 1. **For heights proportional to n there is no numerical test in genus 2;** there the claim rests on the proof.
