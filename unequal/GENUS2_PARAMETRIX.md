# A global Fay-type parametrix for two gas regions (construction on paper, nothing verified)

Goal: replace the patched approximate inverse of THEOREM_AA.md (error O(N^{-1/3}), from local kernels decaying like 1/r at liquid points, steps 5-6) by a global double-contour parametrix as in Theorem H / FF, whose error is controlled by level separation and is e^{-kappa N}. Then the ratio method (RATIO.md: Lemma T, Theorem GF, complex twists, pointwise law) extends to two gas regions.

## 1. The curve
E = C/(Z + i tau Z), the base curve of the Fock weights (genus 1, angles 1/6, 1/2, 5/6, one per family).
One gas region: the integrand lives on the UNBRANCHED double cover E~ = C/(2Z + i tau Z) (this is where Eh and R are single valued; PROOF.md, "Model").
Beyond the threshold (TWOGAS.md, THEOREM_BB.md): the relevant cover is a double cover X -> E BRANCHED at two points b_1, b_2 (Riemann-Hurwitz: genus 2). b_1, b_2 depend on the shape only, not on N. The real structure (complex conjugation on E lifts to X) has three real ovals on X over the real ovals of E: one outer, TWO compact ones O_1, O_2, one per gas region (this is the genus-2 analogue of the compact oval O; for one region the two merge into the length-2 oval of E~).
Abel map A: X -> Jac(X) = C^2/(Z^2 + S Z^2), S the period matrix of THEOREM_BB.md, holomorphic differentials omega_1, omega_2 normalised on A-cycles round O_1, O_2.

## 2. The ingredients
(a) Kernel functions. Fock's discrete Abel map gives, for each black b and white w, meromorphic functions g_b, g_w on E (products of prime forms E(alpha, .) with exponents the coordinates n(b), n(w)) with
      sum_b K(w,b) g_b(zeta) = 0 for every zeta and every interior white w   (Fock; PROOF.md step 1, "Fay").
    This is an identity of functions on E, so it holds for the pull-backs to X. No new input.
(b) The N-dependence. R^N, where R is the action-type function of PROOF.md, is not single valued on X: going round a cycle gamma multiplies it by e^{N <gamma, D>} for a fixed divisor class D (the position of the poles/zeros p_k, q_k and of the branch points). Its multivalued part is absorbed by a Szego kernel with characteristic
      e_N = N A(D) + (t, t) (mod lattice),    which is z_N = (-t + N H, -t - N H) of THEOREM_BB.md (sign conventions as there).
(c) The Szego kernel of X with characteristic e (Fay 1973, Ch. II):
      S_e(P, Q) = theta_S[e](A(P) - A(Q)) / ( theta_S[e](0) E_X(P, Q) ),
    E_X the prime form of X. Properties used: meromorphic in P and Q, simple pole on the diagonal with residue 1, quasi-periodic with the multipliers of e (cancelling those of R^N), and Fay's trisecant identity.
(d) Twist l (a vector, one per region): replace e by e + (l_1, l_2)·(period matrix data), i.e. theta_S[e] -> Th_{S,l}, exactly as Th -> Th_l in genus 1.

## 3. The parametrix
For b in zeta-chart i and w in eta-chart j (charts chosen as in PROOF.md step 1, now one chart per singular point on X):
   P(b, w) = (2 pi i)^{-2} oint_{Gamma_zeta} oint_{Gamma_eta} g_b(zeta)^{-1} g_w(eta) (R(eta)/R(zeta))^N S_{e_N}(zeta, eta) d zeta d eta,
plus the single integral when b lies beyond w in the two tied directions (PROOF.md step 1).
Then, exactly as in steps 1-3 of Theorem H:
 - rows w with all neighbours in one chart: (K P)(w, .) = delta, by (a) and the residue of S_e on the diagonal;
 - rows on the rays between charts: (K P - 1)(w, w') = E^dbl + E^loc, with
     |E^dbl| <= C exp( N ( max_{Gamma_eta} F_{x'} - min_{Gamma_zeta} F_x ) ),
   F_x = log|R| + <x, log|g|> lifted to X;
 - no liquid point enters: the formula is exact off the rays, so the 1/r decay of local kernels never appears.

## 4. The condition that makes the error exponentially small
(C1_X) For every ray point x there are loops Gamma_zeta, Gamma_eta on X in the homology classes forced by the charts with
      min_{Gamma_zeta} F_x > max_{Gamma_eta} F_x + gap,
and a weight phi (as in FF, A2) strictly between the two levels, Lipschitz below the decay rate of E^loc ((C2)-type).
Genus-1 analogue: (C1) of PROOF.md; FF proves it for one region from the six sign changes of F on O, by a stream-function weight. Expected genus-2 analogue: six sign changes of F on O_1 and on O_2 (the two-region version of (S)), with the weight built separately on G_1 and G_2 and glued across the liquid. If (C1_X) holds:
   ||E|| = O(e^{-kappa N}),  the twist loss e^{C_0 |l|} is absorbed for |l| <= lambda_0 N, and the trace telescopes by Fay's trisecant identity on X to d_l log Th_{S,l}(z_N) (as steps 6-7 of Theorem H).
That gives Lemma T, Theorem GF (F_2 = quadratic form read off S, F_1 linear with the shift z_N) and the pointwise 2D discrete-Gaussian law for two gas regions.

## 5. What is not done
1. The branch points b_1, b_2 and the cover X have not been computed explicitly for any shape (they should be where the two gas ovals pinch together at the threshold, THRESHOLD.md).
2. (C1_X) is not checked, numerically or otherwise. This is the crux.
3. The chart/homology bookkeeping on X (which loops each chart needs) is not written.
4. No numerical implementation: it needs genus-2 theta functions with period matrix S, the Abel map of X and its prime form. Numerically feasible (Riemann theta in 2 variables), not started.
5. Consistency check available once 4 exists: at l = 0 the parametrix must reproduce K^{-1} on the gas regions to e^{-kappa N}, and Theorem BB's law with error e^{-kappa N} instead of o(1).

## 6. Update (01:05): most of this already exists in THEOREM_BB.md
- The cover X is TWOGAS.md's S: double cover of E branched at c_0, conj(c_0) (0 < Im c_0 < tau/2), inner oval lifting to O_1, O_2; c_0 exists and is unique (BRANCH.md, Theorem Z). Item 5.1 is done.
- THEOREM_BB.md section 2 already has the global double-contour formula on X: E_{A,B} = double integral of beta_b(zeta) e^{-N int omega} kappa_l(zeta,eta) e^{N int omega} omega_w(eta) over cycles A x B, plus crossing terms e^{l.n_p} J(p). Proposition 2: (a) K E_{A,B} = (intersection number) delta exactly; (b) invariance under moving the cycles; (c) |E_{A,B}| <= poly(N) e^{N(v - u)} when F_x >= u on A and F_y <= v on B. kappa_l is the genus-2 twisted kernel (my Szego kernel S_e). Tested in master.py / invariance.py.
- So the "ingredient" is there. The N^{-1/3} of Theorem AA does not come from the kernel; it comes from the CHOICE of cycles: AA uses steepest paths through the saddles of F_x, and at liquid points the saddle levels of A and B coincide (u = v), giving only poly(N), so AA patches with local kernels and loses N^{-1/3} at the cutoff r ~ N^{1/3}.
- Theorem H (one region) avoids this with FIXED loops per chart (not saddle paths) that keep a gap 2M > 0 along the whole rays, liquid parts included, and exactness off the rays.
Refined crux (C1_X): find, for the two-region charts, fixed cycles A, B on X (independent of x along each ray) with min_A F_x - max_B F_{x'} >= gap > 0 for all ray points x, x', liquid points included, plus an FF-type weight. Then Proposition 2(c) gives e^{-kappa N} and the ratio chain extends. Whether such cycles exist is the open question; at a liquid point x the levels of F_x on any two cycles in the forced classes could be forced to touch (that is what saddle points mean), in which case (C1_X) fails and the N^{-1/3} is intrinsic to the method. Test: compute min over cycles of max F on X along the rays with the bottleneck code (c1bent.py) lifted to X.

## 7. First (C1_X) test at the liquid centre (c1x_centre.py, registered 01:15)  -- NEGATIVE for one pair
tau = .4, sides (1.5,1.5,1), t = .1 (the BB test case); c0 = -1/6 + .136 i, i.e. the branch point sits above p_2 = 11/6. F = Re int omega at x = 0, vertical lines lifted to X by continuity of the root; real periods 1e-14 on every line (continuation consistent).
 Families 0, 1 (q = 1/6, 3/2 vs p = 7/6, 1/2): zeta mins ~ +1.04, +1.15; eta maxs ~ -1.65, -1.76: large gaps (~2.7).
 Family 2 (q = 5/6 vs p = 11/6, the one under the branch point): straight lines d -> 0: zeta min -.311, eta max -.303: gap -.008 < 0; offsets make it worse. Best zeta loop in the strip round 5/6 by bottleneck: -.321 (bending does not help on the zeta side). Eta side bending NOT tested (its strip contains the branch cut; the planar bottleneck code does not apply).
Reading: at the liquid centre the levels of the two classes of family 2 touch to within ~.01 (negative). This is the saddle obstruction of section 6: (C1_X) with fixed cycles seems to FAIL at x = 0 for this pair, which would make the N^{-1/3} of Theorem AA intrinsic to cycle methods, not an artifact. Not conclusive: the eta cycle can still pass on the other side of the branch point (a different lift), which the vertical lines do not explore.
Next: bottleneck for eta cycles on X near p_2 with the cut handled (two-sheet grid).

## 8. Eta side with the cut (c1x_eta2.py, registered 01:25) -- INCONCLUSIVE (homology not enforced)
Two-sheet grid, sheet 1 = deck image F1 = 2F(c0) - F0 (F(c0) = -.3044), cut on Re u = Re c0 between Im c0 and tau - Im c0. Best eta level over loops winding once in v: -1.7645, far below the zeta level -.321.
Not trustworthy: the search accepts any loop winding once in v, on any sheets. Near the strip edges sheet 0 has the poles over q (F0 -> +inf), so sheet 1 has F1 -> -inf there: the loop found can dip into the neighbourhood of a deck image of a pole, i.e. it encircles a different set of singular points and is in the WRONG class. -1.7645 is exactly the family-1 eta level, which supports this reading. A valid search must fix the class: track, for each loop, which singular points (on which sheet) lie on each side, e.g. by a winding number around each of them. Not done.
So the status of (C1_X) at the liquid centre is: family 2, same-sheet vertical/bent loops give gap ~ -.01 (negative); cross-sheet loops are unexplored with the right class. Open.

## 9. Class-safe eta search (c1x_eta3.py, sheet 0, cut as a barrier, registered 01:35)  -- NEGATIVE
Best eta level -0.293 against best zeta level -0.321: gap -0.028 (straight lines: -0.008). Negative in every class-safe variant.
Mechanism: omega vanishes at the branch points (TWOGAS.md), so c0 is a critical point of F on X, and F(c0) = -0.3044 lies between the best zeta and eta levels (to within .02). Both classes of family 2 have to pass the branch-point region (the eta class round p_2 sits directly under c0; the zeta class is its partner across the cut), so their levels are pinned at F(c0): the gap is forced to 0 at the liquid centre, up to grid error.
Reading: this is the saddle obstruction of section 6 made concrete. Fixed cycles cannot separate the levels of family 2 at x = 0, so a global parametrix with error e^{-kappa N} along rays through the liquid centre does not exist in this form, and the N^{-1/3} of Theorem AA is (for cycle methods) intrinsic. This is also what one expects physically: the two gas heights are coupled through the liquid region, whose correlations decay polynomially, so exponentially small corrections to Theorem BB's joint law are not to be expected.
Consequence: the ratio method (twist ~ lambda N, error e^{C_0|l|}) does not extend to two gas regions. Theorem BB (small twists, o(1)) stands; the (100) form for two regions would need a different route (e.g. errors polynomial in N with twists only up to O(log N)). Closed as negative unless a cycle passing c0 on a different lift is found.

## 10. What can still be said for two gas regions (01:45)
Professor Nicoletti asked only for the first variation in delta' of the second term of (100), and for a formula in spectral data. For two regions:
 - F_2 is exactly quadratic for any weights and genus (free energy manuscript, Theorem 1.1, genus g; it does not need the ratio method).
 - Theorem BB (small twists) gives the joint law of (h_1, h_2): a 2D discrete Gaussian with scale matrix from the genus-2 period matrix S and shift z_N = (-t + NH, -t - NH): N-dependent part N H (1,-1), constant part e_0 = -t (1,1). TWOGAS.md's numerics agree (z1 + z2 = 0 mod 1 at t = 0, z = z_N + t(1,1), z1 - z2 linear in N).
 - Turning this into F_1'(0) needs the link "shift of the discrete Gaussian <-> first variation of F_1", which for one region is Theorem GF. For two regions that link is the conjectural part of BN Conjecture 4.16; we cannot prove it by the ratio method (sections 7-9).
So for two regions: conjecture e_0 = -t(1,1), with the shift itself proved (BB, o(1) error) and F_2 proved; the identification with F_1'(0) open.

## 11. F_1'(0) for two regions from Theorem BB alone, conditionally  (01:55)
Nicoletti's question needs only the FIRST variation of F_1 at delta = 0. Heights k in Z^2 near the mean correspond to delta = k/N, and N^2 F_2(k/N) + N F_1(k/N) = const + (1/2) k^T (Hess F_2) k + grad F_1(0).k + (N-linear terms) + o(1). So
Conditional statement. If the expansion (100) holds with an o(1) remainder uniformly for |delta| <= C/N (this is the content of BN Conjecture 4.16 at the microscopic scale), then Theorem BB's law exp(-(1/2)(k+z)^T Q (k+z)) forces Hess F_2(0) = Q and
   grad F_1(0) = Q z_const = -t Q (1,1)^T = -(2 pi/tau) t (1,1)^T,
using the sum rule Q (1,1)^T = (2 pi/tau)(1,1)^T. (The N-dependent part N H(1,-1) of the shift is absorbed by the linear term of N^2 F_2 about its minimum.) Only the sum rule is needed, not the second number a - b.
The sum rule is a property of the cover, not a fit: pi*(dz on E) = omega_1 + omega_2 in the normalised basis of X (the two lifts of the inner oval are the A-cycles), so the symmetric direction (1,1) of S is the period of E, which gives Q(1,1)^T proportional to (1,1)^T with the genus-1 constant 2 pi/tau. (Numerics: 9.635 vs 9.666, 12.559 vs 12.566, TWOGAS.md.)
Consistency: if the two regions merge (k_1 = k_2 = k) the components add to -(4 pi/tau) t, the one-region value F_1'(0) = -(4 pi/tau) t of Conjecture 7.1. 
Status: conditional on (100) at scale 1/N; the condition is exactly what the ratio method proved for one region and cannot prove here.

## 12. Rays away from the centre (c1x_ray.py, c1x_ray2.py, registered 02:05) -- the test itself is suspect
Idea tested: a symmetric twist could use cuts from each gas window outwards, avoiding the liquid centre; then the ratio method would give the symmetric component of grad F_1(0) and the hexagon's symmetry the other one.
Result: family-2 gap negative at every point tried and getting worse: x = s(-1,1,0), s = 0 ... 1.2: -.024 ... -.061; x = s(+-1,+-1,-+2), s = .1, .3, .5: -.040, -.101, -.278 (identical for both signs). Families 0, 1: 2.817 at every x (x-independent to 4 digits).
Why the test is suspect: (i) families 0, 1 do not move with x at all, and family 2 is symmetric under x -> -x, which is not plausible for F_x = F_0 + <x, log|E|> unless the x-terms are nearly constant on these vertical lines; (ii) family 2 is negative even at points that should be in the gas regions, where Theorem BB's local parametrix has exponential accuracy, so the pairing (q = 5/6 with p = 11/6) or the classes are probably not the ones the two-region charts require. So sections 7-9 should be read with the same caveat: the negative family-2 gap may be an artefact of the wrong pairing, not an obstruction. The statement "N^{-1/3} is intrinsic" is DOWNGRADED to "not excluded, not established".
What a correct test needs: the actual chart structure of the two-region parametrix (which zeta and eta classes each row on each ray uses), read off THEOREM_AA.md / BB section 2, and the lines placed accordingly. Not done.

## 13. The actual two-region chart structure (from THEOREM_AA.md, read 02:20) -- sections 7-9, 12 used the wrong charts
- AA's charts: P_ik = double integral with ZETA round p_i and ETA round q_k (the opposite of what my lines assumed: I put zeta loops at the q's). Rows are exact inside a chart; errors live on the interfaces of a partition R_1, R_2, R_3 of {|x| >= eps} (Lemma 4), where the levels satisfy lambda - c+ >= g(eps) > 0, and in a disc |x| < eps round the liquid centre, handled by the saddle expression T with cutoff r ~ N^{1/3}.
- Near 0: on the middle rays lambda - c+ >= const |x|^3 (AA, after Lemma 4), and lambda(0) = c+(0) (the three charts meet at a liquid point). So the gap of the partition method vanishes CUBICALLY at the centre. That, not my family-2 lines, is where the N^{-1/3} comes from: the disc of radius eps must shrink, and the saddle treatment inside it is only polynomially accurate.
- In the liquid region AA's weight is phi = c(x) = c+ = c-: there is no level gap in the liquid at all, but rows there are exact inside charts, so this only matters on interfaces and at the centre.
Corrected reading: sections 7-9 and 12 tested the wrong pairing and are void (kept as a record). The genuine obstruction to an e^{-kappa N} two-region parametrix is the liquid triple point at the centre, where the three charts' levels coincide (lambda - c+ ~ |x|^3). Any global construction must either (a) avoid having three charts meet at a liquid point, e.g. by a partition whose interfaces stay in gas/frozen cells, or (b) accept a polynomial error there. Whether (a) is topologically possible for two gas regions: open. If not, polynomial corrections to Theorem BB are intrinsic to chart methods; the physical heuristic (liquid-mediated coupling of h_1, h_2) suggests they are real.

## 14. Is the triple point avoidable? A topological argument that it is not (02:35, candidate)
Near the liquid centre the plane splits into six sectors (AA, after Lemma 4): three cells {lambda > c} with merging pairs {1,2}, {2,3}, {3,1}, and between them three sectors with lambda < c.
Assumption (A): in a sector with lambda < c next to 0 only ONE chart label is admissible, and the three such sectors carry the three different labels (cyclically 2, 3, 1 between the cells {1,2}, {2,3}, {3,1}). This is what the merging pairs of the adjacent cells say; it is not checked from the formulas.
Claim: under (A), every admissible partition has interfaces accumulating at 0. Proof: interfaces may only run inside cells (elsewhere one label is forced, and an interface needs two admissible labels). For small r the circle |x| = r meets the six sectors in cyclic order; on the arc inside the cell {2,3} its two ends lie in sectors labelled 2 and 3, so the arc meets the interface R_2|R_3. This holds for every small r, so that interface comes arbitrarily close to 0, where lambda - c+ <= const |x|^3 -> 0. So the level gap of any chart partition degenerates at the centre. QED (under (A))
Consequence: with chart parametrices (the only global constructions we have), an e^{-kappa N} error for two gas regions with a liquid centre is impossible; the cubic degeneration gives at best a power of N (AA gets N^{-1/3}). The ratio method therefore does not extend by chart methods, and the conditional statement of section 11 is the best available.
To check: (A), from the critical-point structure of F_x at the liquid centre (which chart's residue survives in each lambda < c sector).
(A) CHECKED from the project's own statements (02:45): THEOREM_AA.md, "Labels": "lambda < c+: exactly one i is admissible, the one that joins at c+" (first half of (A)). The three labels differ: at the centre omega has a double zero at c_0, F ~ Re A s^3 (a monkey saddle where the three charts meet, KERNEL2.md), and x -> s(x) is a diffeomorphism near 0 (AA, Lemma 7); its three descending directions go to the three p's, so the label of the lambda < c sectors is the p reached by the descending direction, which cycles through all three as x turns round 0. KERNEL2.md's check (199/199 liquid points: the isolated label is argmin x) agrees, and argmin x takes all three values on a small circle round 0. So (A) holds, and the claim of section 14 follows: every chart partition degenerates at the liquid centre. (AA, Lemma 4 already says the interfaces near 0 are three straight rays with g >= const |x|^3; the argument shows this cannot be improved by moving them.)
Final status for two regions: the ratio method cannot be run with chart parametrices; Theorem BB + section 11 (conditional F_1'(0)) is what we have.

## 15. Idea killed (10:15): matching at scale 1/N from log-concavity
Idea: if the joint law of (h_1, h_2) were discretely log-concave, the micro slope from Theorem BB and the macro expansion (100) at fixed delta could be squeezed together to give grad F_1(0) without the ratio method. Killed: a concavity (tangent-line) bound is linear in k, while log P(k) has the leading term -(1/2) k^T Q k; at k = delta N the quadratic term dominates and the inequality carries no information at order N. One would need concavity of log P(k) + (1/2) k^T Q k, which there is no reason to expect. (Also: log-concavity of a single height is known when the height on a line is a count of a Hermitian determinantal process, a sum of independent Bernoullis; for periodic weights and for the joint law of two heights it is not known.)

## 16. A non-chart route: loop equations and filling fractions (10:30)
The chart obstruction is specific to contour methods. A different family of methods, loop (Nekrasov) equations for discrete beta-ensembles, gives all-order 1/N expansions in the multi-cut regime with FIXED filling fractions, and then obtains the discrete Gaussian of the free filling fractions by summing over them (Borot-Guionnet, multi-cut beta matrix models, Forum Math. Sigma 2024; Borot-Gorin-Guionnet, arXiv:2601.16377, discrete beta-ensembles and lozenge tilings of not necessarily simply connected domains, with varying filling fractions under affine constraints).
Dictionary: the heights of the two gas regions play the role of the filling fractions. In that framework the matching we need is built in: log Z at fixed filling fraction eps has an expansion N^2 F_2(eps) + N F_1(eps) + ..., smooth in eps, and the oscillating discrete Gaussian of the free filling fractions has its centre given by grad F_1 at the equilibrium. That is exactly (100) at scale 1/N plus the identification of the shift, i.e. the condition of section 11.
The gap: those results are for ensembles with a product-form (Nekrasov) structure: uniform lozenge tilings (holes allowed) and related weights. Our gas regions come from DOUBLY PERIODIC Fock weights, for which no slice of the hexagon is known to be a discrete beta-ensemble, and gas facets are not holes. So the route needs either (a) a Nekrasov-type equation for periodic weights (a vector or matrix analogue, period 2 or 3 in the slice coordinate), or (b) a model where gas facets are replaced by holes with prescribed periodic boundary and the BGG theorem applied, then a comparison. Neither is known to me. This is the most promising non-chart direction; it is a research programme, not a step.
