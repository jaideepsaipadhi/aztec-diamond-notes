Registered before running twogas_joint.py. Sides (N,N,2N), tau=.3, t=.1 and .27; faces f1=(-m,m,0), f2=(m,-m,0), m a multiple of 3 (same gas constant C as at f0), near the two points of best gas statistics (m about 1.22 N).
Prediction. E e^{i(x1 h1+x2 h2)} = C(i x1) C(i x2) * sum_k G(k) e^{i k.x}, C from the regular hexagon, and G(k) proportional to exp(-(1/2)(k+z)^T Q (k+z)): a two-dimensional discrete Gaussian.
 (P1) log G is quadratic: with Q fitted by weighted least squares, max |log G(k) - fit| < .05 at the largest N over all k with G(k) > 1e-3 max G, provided there are at least 7 such k; and the misfit at the largest N is smaller than at the smallest N.
 (P2) Q12 != 0 (|Q12| > .02), Q positive definite, Q11 = Q22 up to 5% at the largest N. (P3) Q changes by less than 10% between the two largest N; z changes with N.
Known weakness: the two gas regions are small, the error at N=18 is perhaps 1e-3.
