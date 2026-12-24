# Registered before shuffle_law.py was run
Claim (SHUFFLE.md): P_n(height label = k)/P_n(0) changes from size n to n+4 (same weights and alignment, angles 0..3/4) only by a relative amount e^{-c n}, also for k proportional to n.
Test: exact law of the height at the central face (300 bits), b=.3, .5, t=.1, n=8, 12, ..., 32. This height is label + local gas noise; the noise does not depend on n. rho_n(k) = |[P_{n+4}(k)/P_{n+4}(0)]/[P_n(k)/P_n(0)] - 1|.
Prediction: (i) for fixed k log rho_n(k) decreases linearly in n; (ii) rho_n(k) grows with |k| but for |k| <= .1 n it stays below 10 e^{-c n/2}, c from k=0,1.
 If the claim held only for |k| << sqrt(n), rho would be of order one at |k| about .1-.2 n already for these sizes.
