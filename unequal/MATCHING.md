# From the threshold law to the two-gas law (two equal sides)
Candidate proof, read only inside the project. a_1 = a_2, shape fixed beyond the threshold: F(th) = -const N. gamma = {Re u = th = 5/6}, |G| = e^{-2F} = G >= 0 (POSITIVE.md).
**Theorem HH.** Let c_0, omega, H, q be the data of Theorem Z / BRANCH.md for this shape (for the half-widths themselves, so H grows like N). Then for j = j*+k, j* = 2H-l_2, k = O(1) (j integer),
   W_j = const_N * exp(-(q/4) k^2) (1+O(1/N)).
 Consequently the weights W_j exp(-(2 pi/tau)(m+j/2+z)^2) of the threshold law converge to the two-gas law exp(-(1/2)(K+zeta)^T Q (K+zeta)), Q11+Q12 = 2 pi/tau, Q11-Q12 = q, with total variation O(1/N) (after the integer shift K_1 -> K_1-l_2).
**Corollary.** For two equal sides and -eps N <= F(th) <= -eps' N the law of the two heights near the neck, proved in STEP4.md/POSITIVE.md, is the two-gas law. This is a second route to THEOREM_BB.md in that window, which does not use the genus 2 kernel.

## 1. W_j is a Coulomb gas
 By Lemma 7, W_j = (1/j!) e_1^{-j} int prod_i G(th+iv_i) prod_{i<k} |f(i(v_i-v_k))|^2 dv/(2 pi)^j, f(u) = Eh(u)/Eh(u-1). Every particle at u carries a charge at u and the opposite charge at u+1 on the double cover D. The energy is
   I(mu) = 2 int F dmu - int int log|f(i(v-v'))| dmu dmu'   (mu of any total mass nu = j/N).
 The interaction is the Dirichlet energy of the odd charge distribution on the torus D: strictly positive definite. So I is strictly convex on all positive measures, and there is one minimiser mu_nu for each mass nu and one, mu*, over all masses.
## 2. The minimiser is the curve of Theorem Z
 Phi(u) = F(u) - int log|f(u-u')| dmu(u') is odd under u -> u+1. On the support Phi(u+0)+Phi(u-0) = const = c(nu), i.e. Phi(u+0) = -Phi(u-0)+c = Phi((u+1)-0)+c. So d Phi continues from the right side of the cut in gamma to the left side of the cut in gamma+1. D cut along both arcs and glued crosswise is the double cover S of E, branched at the ends c_0, conj c_0 of the arc, and omega = d Phi (holomorphic version) is odd on S, with the residues of dF at the p's and q's.
 The edges are soft: omega vanishes to second order at the branch points. The oval O falls into two closed curves O_1, O_2, and int_{O_1} omega = +-c(nu). The chemical potential is d/dnu I = c(nu). *So the free minimum, c = 0, is exactly the condition int_{O_j} omega = 0 of Theorem Z.*
 Conversely take omega of Theorem Z. By uniqueness and the reflection symmetry c_0 lies on gamma. omega has 8 zeros on S: two at each branch point and two on each O_j (BRANCH.md, step 1); none is left.
  So the density (1/2 pi i)omega on the arc has no zero: on O a zero would have to be of even order (symmetry v -> tau-v), which is one too many. And the force on gamma outside the arc has no zero either. Its sign there is fixed by F -> +infinity at q_3; by omega = C s^2 ds at c_0 this makes the density positive. Hence the measure is the minimiser mu*: one arc, soft edges, off-critical. These properties are open, so they hold for nu near nu*.
 Total mass: N nu* = (1/2 pi i) oint omega round the cut = 2H-l_2 by the definition of H (checked below).
## 3. Asymptotics
 W_j is a mean field model with Coulomb repulsion at beta = 2, analytic interaction and potential, strictly convex energy, one off-critical cut. The large-N expansion of Borot-Guionnet-Kozlowski (IMRN 2015, arXiv:1312.6664) applies: log W_j = N^2 A_0(nu)+A_1(nu)-(1/12)log N+O(1/N), A_i smooth near nu*, no oscillating terms in the one-cut case.
  (To be checked against their hypotheses in detail: the variables live on a circle; outside a neighbourhood of the arc the integrand is exponentially small, so one may cut the circle.)
 A_0'(nu*) = 0, hence log W_{j*+k} = const+(1/2)A_0''(nu*)k^2+O((1+|k|^3)/N).
 *Curvature:* d omega/d nu is the odd holomorphic differential nu_- of S, normalised by (1/2 pi i) oint_{cut} nu_- = 1 (in units of N), and -A_0'' = |int_{O_1} nu_-| =: kappa. The odd part of the period matrix gives kappa = q/2, q = Q11-Q12. QED

## 4. Checks
 matching.py (600 digits, W_j from power sums of the loop operator; log W_j interpolated in j after removing the Barnes factor), against H and q of g2pred.py. Shapes scaled by 1, 2, 4, 8:
 * centre minus (2H-l_2): tau=.4: -6.5e-3, -3.4e-3, -1.7e-3, -8.7e-4; tau=.3: -3.1e-3, -1.6e-3, -8.1e-4; tau=.6: -5.6e-3, -2.9e-3, -1.4e-3, -7.2e-4. Halves: O(1/N).
 * curvature minus q/2: tau=.4: -5.9e-2, -1.7e-2, -4.5e-3, -1.1e-3; tau=.3: -2.7e-2, -7.2e-3, -1.8e-3; tau=.6: -2.2e-2, -5.9e-3, -1.5e-3, -4.0e-4. Falls by about 4: O(1/N^2).
 * total variation between the two laws: 7e-5 to 4e-3; it depends on the position of j* between the integers and is not monotone.
 * qexact.py: kappa computed from nu_- directly: 9.3236, 11.5413, 6.5154 against q/2 = 9.3227, 11.5402, 6.5148 (1e-4 relative, the accuracy of g2pred).
 * Discarded: tau=.3 at (96,96,56) and the total variation at tau=.6, (160,160,112), where digits or the floating point range were exhausted.
 A first version compared the second difference at the nearest integer with q/2 and found a constant discrepancy of .05. That was the test: for scaled shapes the nearest integer is off by a fixed fraction of N.

## 5. Not covered
 * F(th)/N -> 0 but -F(th) >> log N: there j -> infinity, j/N -> 0. The expansion is not uniform down to nu = 0 as quoted. For two equal sides the law itself is covered (Theorem DD with Theorem EE); only its simplification to a Gaussian form is not proved there.
 * Unequal sides: G is not positive on gamma; one would need a Riemann-Hilbert or steepest descent argument on a curved arc.
