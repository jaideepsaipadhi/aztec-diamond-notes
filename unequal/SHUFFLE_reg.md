# Registered before shuffle_law.py was run
Claim (SHUFFLE.md): P_n(height label = k)/P_n(0) changes from size n to n+4 (same weights and alignment, angles 0..3/4) only by a relative amount e^{-c n}, also for k proportional to n.
Test: exact law of the height at the central face (300 bits), b=.3, .5, t=.1, n=8, 12, ..., 32. This height is label + local gas noise; the noise does not depend on n. rho_n(k) = |[P_{n+4}(k)/P_{n+4}(0)]/[P_n(k)/P_n(0)] - 1|.
Prediction: (i) for fixed k log rho_n(k) decreases linearly in n; (ii) rho_n(k) grows with |k| but for |k| <= .1 n it stays below 10 e^{-c n/2}, c from k=0,1.
 If the claim held only for |k| << sqrt(n), rho would be of order one at |k| about .1-.2 n already for these sizes.

## Result: the test was unsuitable
The prediction holds in the output (shuffle_law.out), but the height of ONE face reaches k by local bumps, not by the label: b=.3, n=8: P(2)/P(0) about 1e-9, facet cost at least 1e-16. So this says nothing about the claim for the label.
## Second test, registered before shuffle_law2.py was run
D_n(delta) = log E_{n+4} e^{l h} - log E_n e^{l h} (heights from the limit shape value), h = average over the same box |x|,|y| <= R = floor(n/5) for both sizes, l = (2 pi/b) delta n. Here the whole box is lifted, the dominating label is about delta n; the gas noise is the same for both sizes.
Prediction: |D_n(delta)| <= C e^{-c n} for delta = .01, .02, .03 (b=.3, .4), below the bound for lifting the box. If only |k| << sqrt n were covered, or if there were corrections of relative order 1/n in F_2, D would be of order (pi/b) delta^2 n ~ .01-.3 and grow.
Pass: |D| at n=52 below 1e-3 for all delta, and smaller than at n=28 by a factor > 5 unless below 1e-6.

## Result of the second test (shuffle_law2.out): FAILED as registered
b=.3: |D|<1e-3 everywhere; the factor 5 is missed once (delta=.03, t=.3: 4.4). b=.4: delta=.03 gives 1.8e-3 and 3.1e-3 at n=52, no clear decrease. See SHUFFLE.md.
