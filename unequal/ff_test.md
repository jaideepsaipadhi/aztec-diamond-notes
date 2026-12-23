# Test of Theorem FF outside the cone of Theorem Y. Registered before running ff_test.py on the shapes below
Three different sides, Phi_3 < 0 < F(th): (S) holds, but the vertical lines of Theorem Y fail. Height at the central face, exact determinants, t = .05, .3, .6.
Law: gas noise + independent discrete Gaussian, z = t - l_2/2, orientation fixed from the two shapes (6,6,6), (8,8,7) (run before; ratios below: 1.3-7 at three equal necks, .3-.6 at one).
Predicted size of the finite-size error: p_1(t) = W_1 Th(z+1/2)/Th(z), the probability of one path through the narrowest place (pinch3.md; the other necks are negligible here).
 tau=.3: (28,19,18), (20,14,13), (22,15,14), (12,9,8), (26,21,18);  tau=.4: (26,19,18), (20,15,14), (28,20,19).
PASS: total variation <= 1.5 p_1(t) for all 24 pairs (shape, t).

**Result (ff_test.out): PASS, 24 of 24.** TV/p_1 between .32 and .55. Sharper than asked: the ratio depends on t and tau but hardly on the shape.
