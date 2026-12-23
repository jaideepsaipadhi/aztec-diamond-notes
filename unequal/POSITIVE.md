# Positivity of the dressing determinant; corrected range of Theorems CC and DD
Candidate proofs, read only inside the project. gamma = vertical loop u = th+iv, 0 <= v < tau; du/(2 pi i) = dv/(2 pi) > 0. L real unless stated.

**Lemma 6 (closed form).** On gamma the operator C_L with kernel S_L(u,u'+1) dv'/(2 pi) is a convolution in v. Its eigenvalues are
   1/(e^{k} + e^{+-L-k}),  k in (2 pi/tau)(Z + 1/2 +- z),
 all positive. For |Im L| <= pi/2 their real parts are positive.
*Proof.* S_L(u,u'+1) = phi(1+i(v'-v)), phi(w) = Th_L(z+w/2)/(Th_L(z)Eh(0,w)). Under w -> w+i tau phi gets a factor of modulus 1; this fixes the k for which phi(w)e^{kw} is periodic. Let J = (1/2 pi i) int phi(w)e^{kw}dw over Re w = 1. On Re w = -1 the integral is -e^{+-L-2k}J, because Eh changes sign under w -> w+2 and Th_L gets e^{+-L}.
 Between the two lines lies only the pole w = 0 with residue 1: J(1+e^{+-L-2k}) = 1. The eigenvalue is e^{-k}J. For complex L: 1/c has a positive real part iff c has, and Re(e^k+e^{L-k}) > 0. QED  (positive.out: 3 cases, 1e-12.)

**Lemma 7.** (a) |Eh(iv)/Eh(iv-1)| <= k_0 < 1. (b) If a_1 = a_2, then th = q_3 (mod i tau) and G >= 0 on gamma. (c) For any sides G > 0 on the inner oval.
*Proof.* (a) f(u) = Eh(u)/Eh(u-1) satisfies f(u)f(u+1) = -1, f(-u) = -f(u) and f(conj u) = conj f(u), because Eh(u+1) = -Eh(u-1). So |f(-1/2+iv)| = |f(1/2+iv)| and their product is 1: |f| = 1 on Re u = +-1/2. |f| is periodic under i tau, and between these lines f has a zero and no pole; maximum principle.
 (b) u -> 5/3 - conj(u) fixes gamma and exchanges p_1 with p_2 and q_1 with q_2. The factors of q_1,q_2 combine to (-|.|^2)^{2a_1}, so do those of p_1,p_2, and the signs cancel. Eh(iv) is imaginary, giving (-1)^{a_3}, Eh(iv-1) is real; the sign (-1)^{a_1+a_2+a_3} = (-1)^{a_3} of R(u+1)R(u) cancels it.
 (c) R(conj u) = conj R(u) and R(u-i tau) = R(u)/m, |m| = 1, give R^2 = m|R|^2 on Im u = tau/2: the phase of R is constant along the oval, which has no zero or pole. So R(u+1)/R(u) > 0. QED

**Theorem EE (two equal sides).** Let a_1 = a_2, L real, x >= 0. M_L is similar to the positive operator G^{1/2} C_L G^{1/2}. Hence
   D_L(x) = det(1+xM_L) = prod_n (1+x lam_n), lam_n >= 0,   D_L(x) >= 1,   W_j >= 0 for every j,
 and in the law of pinch3.md, tilted by any e^{L K_1}, **the number j of paths through the neck is a sum of independent Bernoulli variables** with parameters lam_n/(1+lam_n). In particular its law is log-concave.
 Moreover ||(1+G^{1/2}C_LG^{1/2})^{-1}|| <= 1 for |Im L| <= pi/2 (C_L is accretive there), so |S*_L| <= C(1+max_gamma |G|) = C(1+e^{-2F(th)}) away from the poles.
*Proof.* Lemmas 6, 7 (b); the kernel is smooth, so the operators are trace class. W_j Th_L(z+j/2)/Th_L(z) is the j-th elementary symmetric function of the lam_n. QED
 So condition (D) of DRESSED.md holds, with d_0 = 1, for two equal sides.

**Corollary (range for two equal sides).** Theorem CC holds for a_1 = a_2 with Phi_1 >= delta N and Phi_3 >= -eps N, eps = eps(delta,tau) > 0, instead of Phi_3 >= -C log N; the same for Lemma 3 and steps 1-3 of THRESHOLD.md, with eps depending also on d.
*Proof.* All exponents change by O(eps N): the remaining zeta loops keep the level delta N, the eta level is <= eps N, |S*| <= C e^{2 eps N}. The gap stays positive. In Lemma 3 (b) the gain c'N is fixed by d; take eps small against c'. QED
 This is a window of linear size *into* the two-gas region, where j is of order N.

**Lemma 8 (unequal sides, near the threshold).** Let |a_1-a_2| <= eps N, Phi_1, Phi_2 >= delta N, F(th) >= -C log N. Then for real L in a compact set and x in a compact subset of [0,infinity): D_L(x) >= 1 - o(1), and the numerator of S* is <= N^{C'}.
*Proof.* For a_1 = a_2 the function F on the loop through q_3 has its only minimum on the inner oval, nondegenerate of size N; by continuity this holds on the vertical loop through th for small eps. So |G| <= e^{-2F(th)} e^{-cN|v-tau/2|^2} on gamma.
 With Lemma 7 (a) and |Eh(iv)/Eh(iv-1)| <= C|v| the absolute integral for W_j is at most both e^{-2F(th)j} K^{j^2} N^{-j^2/2} G(j+1) (Selberg) and N^{Cj} k_0^{j(j-1)}. For j <= J (fixed, large) Laplace's method and Lemma 7 (c) give W_j = weight(j)(1+o(1)) > 0. For J < j <= eps' N the first bound is <= (N^{C} K^j (j/N)^{j/2})^j <= N^{-j}; for j > eps' N the second one is.
 The numerator of S* has the same integrals with bounded extra factors c^j. QED
 So Theorem CC holds under the hypotheses of Lemma 8.

## Correction to DRESSED.md and THRESHOLD.md
 There I wrote that three different sides are covered by "Phi_3 >= -C log N". That hypothesis does not reach the threshold for unequal sides: the threshold is F(th) = 0, th != q_3, and F(th)-Phi_3 is positive and grows linearly in N ((12,10,8): .26, (24,20,16): .53, (36,30,24): .79 at tau = .4). Theorem CC was stated correctly but covered the threshold only for two equal sides.
 With Lemma 8 it covers the threshold also for sides that are nearly equal in pairs (|a_1-a_2| <= eps N, eps not computed). For general sides the level conditions with loops through th are open.

## Observation (not proved)
 For unequal sides G is not real on gamma, but the leading eigenvalues of M_L (up to four, above the rounding level) are real and positive in all 80 random shapes of positive_scan.out (tau in [.25,.9], |L| <= 2) and in the 3 shapes of positive.out. If this is general, the Bernoulli statement holds for all sides.
