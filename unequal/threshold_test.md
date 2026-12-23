Registered before running threshold_test.py. Centred hexagons, sides N*(l1,l2,l3), face f0 = centre, A=B.
Conjecture: one gas region with the formula of Theorem X iff log|R| has six sign changes on the inner oval, i.e. g(l) > 0 (threshold.py); then the error is about e^{-gN}.
For sides (1,1,1+rho): g>0 iff rho < rho_c = D(0)/|D(2/3)| - 2, D(x) = 2 sum_{n odd} cos(pi n x)/(n sinh(pi n tau/2)).
Test: tau=.3,.45, t=.1,.27,.4 (max of the error over t and l). Shapes (1,1,1.25),(1,1,1.5),(1,1,2),(1,1,.5),(1,1.5,2), largest N=16 (12 for the last and for (1,1,2)).
 PASS if (a) g>.2: error at the largest N < 10 e^{-gN}; (b) g<-.1: error at the largest N > .01. |g| in between: no claim.
