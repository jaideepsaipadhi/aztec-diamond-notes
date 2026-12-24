# Heights proportional to n: hypothesis (H) for the two-periodic weights (Theorem MM)
**23 December, later: sections 1, 2 and the step on means in section 4 contained an error and a gap; corrected in NOTES 12.144 and in the paper (sections 2 and 5 of the shuffling manuscript). The theorem is unchanged.**
Candidate proof, second version after one hostile read (see the end), read only inside the project. Class: Aztec diamond, angles 0, 1/4, 1/2, 3/4, curve C/(Z+i b Z), any t (t = 0, 1/4, 1/2, 3/4: the weights of Berggren-Nicoletti 4.6).
**Theorem MM.** There are delta_0, c, C > 0 (depending on b) such that for all n and all labels |k| <= delta_0 n
   P_n(k) = Z^{-1} exp(-(pi/b)(k+t)^2) (1+O(e^{-cn})),   k in Z (n = 1, 2 mod 4) or Z+1/2 (n = 0, 3 mod 4).
So for these weights (100) has F_2 exactly quadratic, F_1 exactly linear and no further terms, for heights proportional to n.

## 1. The twisted kernel for l proportional to n
W = box |x|,|y| <= eps n round the central face f_0, S = average over W of h(f)-c_f, tilt e^{lS}, l = lam n, |lam| <= lam_0; lam_0 is chosen after eps.
T_l(v) = sum_k exp(lk-(pi/b)(k+v)^2). For l = (2 pi/b) k_0 completing the square gives T_l(v) = e^{(pi/b)k_0^2} e^{-lv} T_0(v); in general the same with l' = l-(2 pi/b)k_0 bounded. So
  T_l(z+eta-zeta)/T_l(z) = e^{-l(eta-zeta)} * (bounded factor, as in Theorem G).                                   (1)
Theorem G (crossing/PROOF.md, section "Theorem G", and Section 8 of the draft): P_l = exact double contour formula with this factor; K_l P_l = 1 except next to the cut (axis from f_0 to the side). The mismatch there comes from loops Re zeta = +-1/4 and Re eta = 0, 1/2 on which, for every point of the axis, F <= -M (eta) and >= M (zeta), M>0.
**On these loops Re is constant, so (1) changes the size of the integrals only by e^{|l| * (difference of the real parts)} <= e^{C_0 |lam| n}, C_0 <= 2** (the real parts are 0, 1/2, +-1/4 and their lifts; the factor e^l of the cut is included). Same-side errors are <= C e^{-(2M-C_0|lam|)n}, small for |lam| <= M/C_0.
 Checked on the whole axis x=y (tilt_check.out): on Re = 0, 1/2 the action is >= M, on the loop used (Re = 3/4 above f_0, 1/4 below) <= -M (signs as in tilt_check.py), M = .313, .163, .087, .013 for b = .3, .4, .5, .8, i.e. M = 1/sinh(2 pi b) up to 1%. On the other of the two loops this is false (values up to .66): the choice of the side matters.
The only term that is not small is the one at the end f_0 of the cut, of size e^{l}-1 there and decaying with the distance.
## 2. Removing the end of the cut
The tilt e^{lS} differs from the twist at f_0 by a neutral pull, so in W the potential can be chosen as a *smooth* field A without a cut, |A| <= C lam/eps, uniform curvature l/|W|. Let W subset W_1 subset W_2 subset W_3 subset W_4 be boxes with distances >= eps n, all well inside the gas region.
 * Q = inverse in the full plane gas with the field A (cut off outside W_4): Neumann series, decay rate c/2, if C lam_0/eps <= a_0.
 * Outside W the field is flat with holonomy e^l; P_l in the corresponding gauge has the form (gas kernel, one integral) + (double integrals of size e^{-(2M-C eps-C_0|lam|)n}); its first part agrees with Q up to e^{-c eps n}.
 * R(.,w) = chi_4 Q(.,w) for w in W_3 (chi_4 = 1 up to distance eps n/2 from W_3, 0 near the edge of W_4, so that its gradient is at distance >= eps n/2 from every w in W_3), R(.,w) = (1-chi_1) P_l(.,w) for the other w (chi_1 = 1 on W_1, 0 outside W_2).
 The errors K_l R - 1 sit in the rows of the annuli and of the axis. For columns in the same set: single integrals connect points at distance >= eps n: e^{-c eps n/2}; double integrals: e^{-(2M-C eps-C_0|lam|)n}. Passing from the smooth gauge to the one with a cut costs at most e^{C|lam| n}: choose |lam_0| small against c eps. So the error matrix E has, on this set of rows, a block of norm <= e^{-c_1 n}, and E vanishes on the other rows. Then K_l^{-1} = R(1+E)^{-1} exists and equals R up to R E (1+..).
 **Lemma 29.** For |lam| <= lam_0, in the smooth gauge |K_l^{-1}(b,w)| <= C e^{-c|b-w|/2} + C e^{-c_1 n} in W. The same for complex l with |Im l| <= const.
 Test (tilt_decay.out; n=32, box of half side 8, exact arithmetic): decay rate per unit at delta = 0, .02, .04, .07: b=.3: 1.31, 1.32, 1.30, 1.25; b=.4: .91, .95, .93, .92.
## 3. The generating function
**CORRECTION: the telescoping claimed here for the Aztec diamond is not written anywhere (it is for the hexagon, Theorem H). Replaced: E e^{l label} is conserved by shuffling up to a relative error e^{-cm+2|l|}, and its limit is T_l/T_0 by Theorem 1.2 and uniform integrability.**
 d/dl log E e^{lS} = E^{(l)} S is computed as in Theorem G/H, steps 6-7: exact telescoping along the cut from a face in the annulus to the side gives d_l log T_l(z) + c up to e^{-c_1 n}; between the annulus and W the mean height differs from c_f by the response to the curvature, O(l/n^2) per face. Integration:
   E e^{lS} = e^{O(1)} T_l(z)/T_0(z) for |l| <= lam_0 n.                                                          (2)
 *Upper bound for labels.* With label = nearest integer to S (Prop. 27) and |S-label| <= eta: P(label = k) <= C e^{eta|l|} e^{-lk} T_l(z)/T_0(z); this is weak by e^{eta |l|}, eta fixed and small.
## 4. Tilted version of LABEL.md
 Lemma 29 is input (D) for the measure P^{(l)} tilted by e^{lS}. The curvature l/|W| = O(1/n) changes the gas noise and the offsets c_f by O(1/n). So Lemmas 25, 26, 28 and Prop. 27 hold for P^{(l)} uniformly in |l| <= lam_0 n: with bad = {the labels seen by the two families of faces disagree, or one of the averages is not within eta of an integer},
   P^{(l)}(bad) <= e^{-c(eta) n}.
 Hence for l = (2 pi/b)(k+t):  P(bad, label k) <= e^{-c(eta) n} e^{-lk+eta|l|} E e^{lS} <= C e^{-c(eta) n + 2 eta |l|} G(k),   G(k) = exp(-(pi/b)(k+t)^2).        (3)
 *Order of constants:* fix eta = 1/8, this gives c(eta); then |l| <= lam_1 n with lam_1 <= c(eta)/(4 eta). So P(bad, label k) <= C e^{-c_2 n} G(k) for |k| <= delta_0 n.
## 5. Conclusion
 One shuffling step: |P_m(k)-P_{m-1}(k)| <= C e^{-c_2 m} G(k) for |k| <= delta_0 m. For n fixed, N = n + 4j: the weights at size n in the chain from N are again w (torsion). Summation: P_n(k) = P_N(k) + O(e^{-c_2 n}) G(k) uniformly in N. For N -> infinity P_N(k) -> G(k)/sum G by Theorem 1.2 of Berggren-Nicoletti. So P_n(k) = G(k)(1/sum G + O(e^{-c_2 n})). QED
 No lower bound for P_m(k) and no induction in k is needed.
## Hostile read (23 December 2026)
 * Sign of the action on the loops along the whole axis: checked, see section 1. The first version did not say which loop is used on which side.
 * Loss from the pull: C_0|lam| instead of |lam|. Harmless.
 * Cutoff chi_4: its gradient has to stay away from W_3. Corrected.
 * Where E must be small: only the block of E with rows *and* columns in the exceptional set (axis outside W_2, annuli). Columns w in the liquid or frozen region give large entries E(s,w), but K_l^{-1} = R - R (1+E_ss)^{-1} E needs only that E_ss is small. For b, w in W: R(b,s) = 0 for s on the axis outside W_3, and E(s,w) is small. So Lemma 29 holds.
 * Torsion: the creation probabilities repeat after 4 steps to 1e-15 for t = 0, .1, .23, and not earlier (tilt_check.out). After 4 steps the colours are restored; the label is shifted by the integer 1 with respect to the boundary, and not at all with respect to the limit shape.
 * No error that changes the statement was found. I read it myself; a second reader is missing.
## Points for a referee
 1. Section 1 uses the proof of Theorem G, which is itself only checked inside the project (sec8*.py: full error matrix for n <= 14).
 2. Section 2: columns w near the edge of W_3 and near the axis; the change of gauge.
 3. (2) is used only as an upper bound. The step "response O(l/n^2) per face" is the linear response of the gas (Lemma (L)).
 4. Section 4: Prop. 27 for P^{(l)} needs the noise M^{(l)} -> M uniformly; curvature O(1/n).
 5. For other weights and higher genus: needed is a level M as in section 1 for the exact formula, and Theorem 1.2 locally uniformly in the divisor. Not done. For large pulls the statement fails where the gas region ends (QUADRATIC.md: delta_c about 2b/sinh(2 pi b)).
**Relation to the tests.** macro and shuffle_law2 (b=.3 good, b=.4 undecided at n <= 52): the constants are not explicit, so the undecided case is neither explained nor in contradiction.
