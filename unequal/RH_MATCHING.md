# Matching for unequal sides: steepest descent for the dressed kernel
Candidate proof at the level of a detailed sketch, read only inside the project. For unequal sides G is not positive on gamma, so the Coulomb gas argument of MATCHING.md is not available. The jump of the dressed kernel (DRESSED.md, Lemma 1) is a Riemann-Hilbert problem, and its steepest descent needs only signs of the level function F of Theorem Z.
Notation: S = double cover of E branched at c_0, conj c_0; F = Re int_{c_0} omega on S, odd under the exchange of sheets; O_1, O_2 the lifts of the inner oval.

## 1. The zero set of F
**Lemma 22.** The zero set of F in the upper half of E (it is well defined there, F -> -F) consists of three legs from c_0 and possibly one more arc.
 *Type A:* F changes sign on O_1. One leg goes from c_0 to the inner oval, two go to the outer oval, and the extra arc joins the inner to the outer oval.
 *Type B:* F has one sign on O_1. All three legs go to the outer oval; there is no other arc.
*Proof.* omega has no zeros besides the double zeros at the branch points and one maximum and one minimum on each O_j (BRANCH.md, step 1). On each of the three arcs of the outer oval between two al's F runs monotonically from -infinity to +infinity: one zero. On O_1 there are two zeros or none, and F = -F on O_2 over the same points. So the arcs have 3+3 = 6 ends (type B, all at c_0 and the outer oval) or 3+5 = 8 ends (type A).
 By the maximum principle (normal derivative 0 on the ovals) every component of the complement has a pole al_k on its boundary. This excludes two legs to the inner oval, an extra arc with both ends on the inner oval, and closed curves. What remains is the statement. QED
 *Check* (types_legs.out): 80 random branch points and tau: 37 of type A, 43 of type B, the leg and the sign criterion agree in all cases.
 My first version claimed type A always; the first run refuted it (30 of 60). A second program contradicted the first one because it lost the sign of omega at its zeros on the oval; corrected.
**Where type B occurs.** Type B surrounds the shapes whose two smaller half-widths are equal (Re c_0 = 0, 1/3, 2/3). Near the threshold it shrinks to these: for Im c_0 = (1-eps)tau/2 the largest distance of Re c_0 from {0,1/3,2/3} is .004-.013 at eps = .1 and at most .004 at eps = .03. Shapes with the two *larger* half-widths equal are always of type A (reflection symmetry: the leg is the symmetry line).

## 2. Theorem II
**Theorem II.** Shape fixed beyond the threshold, of type A, any three sides, the neck being the one of the leg. Then, for real L and x > 0 in compact sets,
   S*_L (with xG in place of G) = e^{N(...)} kappa_{S,(L,log x)} (1+O(1/N)) away from c_0, kappa_S the Szego kernel of S twisted along O_1, O_2 (AA, section 0),
   D_L(x) Th_L(z)/(D_0(1)Th_0(z)) = Th_{S,(L-log x, log x)}(z_N)/Th_S(z_N) * e^{(real) N log x+...} (1+O(1/N)).
 So the law W_j exp(-s(m+j/2+z)^2)/sum converges to the two-gas law, with total variation O(1/N).
*Proof.* 1. *Problem.* For fixed eta the function y(zeta) = S*(zeta,eta) on the cover D has the multipliers of S, a simple pole at zeta = eta, and on gamma+1 the jump y_left-y_right = -G y(.-1). It is characterised by this if D_L(x) != 0.
 2. *g-function.* Let Phi be the holomorphic version of F on D cut along Gamma and Gamma+1, where Gamma = the leg of type A from c_0 to the inner oval with its mirror image. Phi is odd under u -> u+1, and it continues from one side of Gamma to the opposite side of Gamma+1 (MATCHING.md, section 2; this uses no positivity). Conjugate y with e^{N(Phi-F)}; this replaces e^{-2F} by e^{-2 Phi}.
 3. *Signs.* The three legs bound three sectors at c_0. On D the two sectors at the sides of Gamma have Re Phi < 0, the third one, between the outer legs, has Re Phi > 0 and contains the pole q. So gamma can be deformed to Gamma, continued from c_0 inside the third sector to q, where the jump e^{-2 Phi} is exponentially small.
  Beside Gamma e^{2 Phi} is exponentially small on both sides: the usual factorisation of the triangular jump into (upper triangular)(antidiagonal)(upper triangular) opens a lens. On Gamma the antidiagonal jump remains.
 4. *Outer solution.* The antidiagonal jump glues the two sheets crosswise. The solution is a function on S with one simple pole, the behaviour s^{-1/2} at the branch points and the multipliers of L and log x: the Szego kernel. It exists because Th_S > 0 at real arguments.
 5. *Local solution* at c_0, conj c_0: Phi = const*s^3(1+...), the standard Airy case. Matching error O(1/N). On the inner oval nothing special happens: Gamma crosses it, and Re Phi != 0 beside it.
 6. Small norm: error O(1/N). In particular D_L(x) != 0 for large N (deform from L, x where it is known, or use that the homogeneous problem has only the solution 0).
 7. d_L log(Th_L D_L) is the constant term of S*_L (Lemma 5), and x d_x log D_L = tr(xM(1+xM)^{-1}) is an integral of S*(u,u'+1) over gamma. Insert kappa_S; Fay's variation formulas on S give the logarithmic derivatives of Th_S. Integrate. QED
**Corollary (window for unequal sides).** Near a marginal shape as in THRESHOLD_ALL.md (S0) all shapes beyond it are of type A. There S* is bounded by powers of N, so ||(1+M)^{-1}|| <= e^{C eps N} for F(th) >= -eps N. With this bound the proof of Theorem GG works in the window -eps N <= F(th), eps small and fixed. So for unequal sides, too, the threshold law is proved (candidate) up to a linear distance into the two-gas region, and there it is the two-gas law.
 (For F(th)/N -> 0, -F(th) >> log N, the arc Gamma shrinks like (j*/N)^{1/2}; after rescaling the problem has a limit, the Gaussian weight, uniformly. Not written out.)

## 3. Checks
 matching_unequal.out (W_j by 400-digit arithmetic, H and q from the genus 2 curve), sizes doubling:
 * tau=.4, (12,10,8)x1,2,4,8: centre error -1.3e-2, -7.5e-3, -4.0e-3, -2.0e-3; curvature error -.21, -7.5e-2, -2.2e-2, -5.8e-3.
 * tau=.3, (28,24,18)x1,2: -4.5e-3, -2.3e-3; -4.5e-2, -1.2e-2. (48,36,30): -5.1e-3; -5.6e-2.
 * Two small shapes, (14,12,9) and (24,18,15), gave no number: j* < 1, where the interpolation used by the program fails.
 The rates are O(1/N) and O(1/N^2) as for two equal sides.

## 4. Correction: special shapes at the threshold
 Theorem GG is stated for marginal shapes with a *nondegenerate* lowest maximum (S0). I described this as "every shape". It leaves out the shapes whose two smaller half-widths are equal, a_j = a_k < a_i. There F(4/3-u) = -F(u) (for i = 1; combine the reflection with F(u+1) = -F(u)), the maximum and the neighbouring minimum approach each other symmetrically, and at the threshold F has a triple zero: th is degenerate. In terms of sides: (1,1,1-rho), one side much shorter than two equal ones.
 (Update: the law at these shapes is in TACNODE.md.)
 At these shapes, and beyond them in the type B region, two necks open together. Neither the threshold law nor Theorem II applies; THEOREM_BB.md (fixed shapes beyond the threshold) and ONEGAS_PROOF.md (before it) are not affected.
