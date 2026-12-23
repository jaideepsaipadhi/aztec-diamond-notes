# Hypotheses of Borot-Guionnet-Kozlowski for the weights W_j (completes MATCHING.md, section 3)
Reference: arXiv:1312.6664 = IMRN 2015, 10451-10524. Numbering as there. Two equal sides. The check was made from the text of the hypotheses and main statements; their proofs in sections 6-8 were not re-read.

**The model.** j particles v_i on the circle R/tau Z, density (1/j!)(2 pi e_1)^{-j} prod G(v_i) prod_{i<k}|f(i(v_i-v_k))|^2. In their notation beta = 2, r = 2, number of particles j, two-body function T(x,y) = -(j^{-1})(2F(x)+2F(y)) + log(|f(i(x-y))|^2/(x-y)^2). The diagonal terms are constants, because the second part depends on x-y only.

| Hypothesis | Status |
|---|---|
| Domain: finite union of compact intervals of R | Take A = [eta, tau-eta]. Lemma 20 below: the rest of the circle contributes a relative error e^{-cN} |
| 2.1 regularity, 5.1: T holomorphic near A x A | F: the only singularity on gamma is v = 0 (the pole q_3), outside A. On gamma 2F is the logarithm of the positive analytic function 1/G. Second part: Eh(iv) has zeros only at v in tau Z, removed by (x-y)^2 at 0 and excluded at +-tau since \|x-y\| <= tau-2 eta; Eh(iv-1) has none |
| 2.1 uniqueness of the minimiser | Lemma 21 (strict convexity) |
| 3.2 local strict convexity | Lemma 21, for all signed measures, not only those of mass 0 |
| 3.1: T_eff < 0 outside the support | the force on gamma outside the arc has no zero and points to the arc (MATCHING.md, section 2) |
| one cut, soft edges, off-critical | the density has square root edges and no zero inside (MATCHING.md, section 2: all 8 zeros of omega are accounted for) |
| dependence on N: T = sum N^{-p}T^{[p]} | for j = j*+k: N/j = (1/nu*)(1-k/j), so T = T^{[0]}+j^{-1}T^{[1]}, exactly, with T^{[1]} = (2k/nu*)(F_1(x)+F_1(y)), F = N F_1 |

**Lemma 20 (cutting the circle).** Choose eta with F_1 >= c > 0 for |v| <= eta (possible: F -> +infinity at v = 0). The contribution to W_j of configurations with a particle in |v| < eta is at most e^{-cN} W_j for |j-j*| <= const.
*Proof.* As |f| <= 1 (Lemma 7), it is at most (2 eta/(2 pi e_1)) e^{-2cN} W_{j-1}. The W_j Th(z+j/2)/Th(z) are elementary symmetric functions of nonnegative numbers (Theorem EE), hence log-concave in j; j* is the free minimum, so W_{j-1}/W_j <= e^{o(N)} near j*. QED
**Lemma 21 (the interaction).** On the circle of length tau, -log|f(iv)| = sum_k c_k e^{2 pi i k v/tau} with
   c_k = (pi/tau) tanh(K/2)/K,  K = 2 pi|k|/tau,  c_0 = pi/(2 tau).
 All c_k > 0. So the quadratic form is strictly positive on all signed measures of finite energy.
*Proof.* h = -log|f| is harmonic in the strip |Re u| <= 1/2 except for the logarithmic pole at u = 0, periodic under i tau, and 0 on Re u = +-1/2 (Lemma 7 (a)). So it is the Green function of the cylinder with zero boundary values. Its k-th coefficient is A sinh(K(1/2-|x|)), with the jump of the derivative at x = 0 equal to -2 pi/tau: 2AK cosh(K/2) = 2 pi/tau. At x = 0 this is c_k. QED  (bgk_check.out: 3 values of tau, 5 coefficients, up to the 1/n error of the quadrature.)

**Result.** For soft edges and beta = 2 the exponent is gamma = (3+1+1)/12 = 5/12. With j! and Stirling: log W_j = j^2 A(nu)+B(nu)-(1/12)log j+O(1/j).
 *Check of the logarithm* (bgk_check.out): fit of log W at its top for scaled shapes: -.08327, -.08328, -.08325 in three families, against -1/12 = -.08333.

**Uniformity.** Two places need the expansion uniformly in a compact family of functions T, which the paper does not state as a theorem as far as I have seen:
 (1) k = j-j* in a bounded interval (T^{[1]} depends on k);
 (2) nu* = j*/N -> 0 (F(th)/N -> 0). Put v = tau/2+nu^{1/2}x. Then T depends smoothly on nu^{1/2} up to nu = 0, where it is the Gaussian unitary ensemble; all hypotheses hold uniformly, with one cut, for nu in [0,nu_0].
 The constants there depend on T through bounds on a complex neighbourhood of A, the convexity constant and the distance from criticality, all of which are uniform. I take the uniform version for granted; a referee may ask for it.
 With (2), Theorem HH holds with error O((1+|k|^3)/j*) as soon as j* -> infinity, that is for -F(th) >> log N. **This removes the first item of MATCHING.md, section 5.**
 *Check* (slow_growth.out, tau = .4, eight shapes, j*/N from .088 down to .014, a up to (100,100,78)): centre error times j* q/2 is -.064 to -.078, curvature error times j*^2 is -.061 to -.078. Bounded, and for small j*/N close to -1/12, the value of the unitary ensemble (from -(1/12) log j).
**Tails.** Large |k| in the total variation: log-concavity of W_j Th(z+j/2) and the Gaussian form for bounded k give exponential tails. So the total variation is O(1/j*).
