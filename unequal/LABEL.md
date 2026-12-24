# The label of a gas region: hypothesis (G) of SHUFFLE.md, without contours
**SUPERSEDED IN PART (same day).** Lemmas 26 and 28 (cells, polymer expansion, tree bound for cumulants) are no longer needed. Simpler proof of Prop. 27: put discs of fixed radius R in m = rho n cells. If S is not near an integer, then for half of the cells either the disc average differs from S (variance bound and Markov, factor 4^m against e^{-c R eta m}), or the disc average is not near an integer (local events in distant discs; exact determinant with block diagonal part, so nearly independent, probability <= (2 eps(R))^{m/2}).
 Input left: decay of the kernel (D). The variance bound Var(h(f)-h(g)) = v_f+v_g+O(e^{-c|f-g|}) is now proved, including v_f = O(1).
Candidate proof, second version after one hostile read (two gaps closed, one error corrected, see the end); read only inside the project. Aztec diamond, any genus; one gas region written, several are treated in the same way.
**Input (D).** W = box of side eps n inside the gas region, at positive distance (times n) from its edge. In a suitable gauge |K^{-1}(b,w)| <= C e^{-c|b-w|} for b, w in W, C, c independent of n (Berggren-Borodin: K^{-1} there = inverse of the full plane gas + O(e^{-cn})). Full plane gas: mean height of the face f = k + c_f, c_f as in aztec_macro.md.
## 1. Neutral pulls
**(L) Locality.** Let A be a real potential in W with |A| <= a_0 (small against c, C), K_A = K e^A (a positive measure). Then K_A^{-1} decays in W at rate c/2. For four faces, Cov_A(h(f1)-h(f2), h(g1)-h(g2)) = O(e^{-c' d}) if f1, f2 and g1, g2 can be joined by paths in W at distance d: the covariance is a double sum of products K_A^{-1}K_A^{-1} over the edges crossed. The height differences do not depend on the paths.
 Consequence: there are numbers v_f = O(1) (depending on A) with Var_A(h(f)-h(g)) = v_f+v_g+O(e^{-c'|f-g|}). [Take cross differences; the four-point statement says that Var(f,g) is a sum of a function of f and one of g up to the error.] For weights with sum w_f = 0:
   Var_A(sum w_f h(f)) = -(1/2) sum sum w_f w_g Var_A(h(f)-h(g)) <= C sum w_f^2.   (*)
 Higher cumulants in the same way: a joint cumulant of neutral combinations that contains two charges at distance d is O(e^{-c'd}).
**Lemma 25.** F, F' sets of >= a n^2 faces of W, S_F = average over F of h(f)-c_f. Then E exp(l(S_F-S_{F'})) <= C for |l| <= l_0 n, so P(|S_F-S_{F'}| > eta) <= C e^{-l_0 eta n}.
*Proof.* The potential for a neutral charge density of size l/n^2 is O(l/n) <= a_0. Let G(l) = log E. G(0)=0, G'(0) = E(S_F-S_{F'}) = O(e^{-cn}) by (D), and G''(l) = Var_A(S_F-S_{F'}) <= C n^2 (1/(a n^2))^2 = O(1/n^2) by (*), for all |l| <= l_0 n. So G(l) = O(l^2/n^2) = O(1). QED
 (The first version of this proof used the mean instead of the variance and asserted the needed bound; what had been justified there gave only O(n).)
**Lemma 26.** Divide W into r = rho n equal cells. In each cell j let at most one charge l_j, |l_j| <= l_0, sit at a face f_j at distance >= L from the edge of the cell. F = all faces of W. Then
   E exp( sum_j l_j (h(f_j)-c_{f_j}-S_F) ) = prod_j M_{f_j}(l_j) exp(O(kappa r)),   kappa -> 0 as L -> infinity, then rho -> 0, then n -> infinity.
 The same with p charges in each cell, |l| <= l_0, mutual distance >= L >= C p, and kappa p r in place of kappa r.
*Proof.* Potential: neutralise each cell by its own uniform background; a cell then has no net charge, and its field outside decays like a dipole, so that |A| <= C l_0 (1 + p/L) + small everywhere: (L) applies. log E as a function of the l_j: mixed second derivatives of different charges are covariances O(e^{-c'|f_i-f_j|}) + O(1/n^2) (from S_F), summed over pairs: r O(e^{-c'L}) + O(rho^2).
 The derivatives in l_j alone differ from those with all other charges 0 by third cumulants of the same kind. QED
 *Correction:* the first version allowed arbitrary sets of r faces. For clustered sets the potential is not small and the lemma is false.
 Test (neutral.out): log E e^{l(h(f)-h(f'))} for |f-f'|=4, 8, 12 against 16: b=.3: 7e-7, 2e-11, 0; b=.4: 2e-5, 1e-8, 2e-9; b=.5: 1e-4, 3e-6, 2e-6 (l=.5). Four alternating charges: twice the pair, minus three interactions of neighbours.
## 2. S_F is close to an integer
**Proposition 27.** For every eta>0 there is c(eta)>0 with P( dist(S_F, Z) > eta ) <= e^{-c(eta) n}.
*Proof.* Use faces of one class (c_f=c_0, M_f=M) in the inner parts of the cells of Lemma 26, on a grid of mesh L; N = N(rho) n of them per cell. X_f = h(f)-c_0-S_F. Let nu_j = empirical distribution of X_f in cell j.
 (i) *Upper bounds in most cells.* Let q >= 0 be a polynomial in e^{+-lam x} with exponents <= l_0 in absolute value, theta>0, T>0. Claim: outside an event of probability e^{-cr} fewer than delta r cells have int min(q,T) d nu_j >= (1+theta) E_M q.
  For p fixed let Y_j = average of q(X_{f_1})...q(X_{f_p}) over p-tuples of different faces of cell j. For a set J of delta r cells E prod_J Y_j <= (E_M q)^{p delta r} e^{kappa p r} by Lemma 26 (for q with positive coefficients term by term; in general by Lemma 28 below). If the inequality of the claim holds in cell j, Y_j >= ((1+theta) E_M q)^p (1-O(p^2/N)), because q >= min(q,T) and min(q,T) is bounded.
  There are at most 2^r sets J. Markov: probability <= 2^r (1+theta)^{-p delta r} e^{kappa p r}(1+o(1))^r. Choose p with (1+theta)^{p delta} > 4, then kappa < 1/(4p).
  **Lemma 28.** Let q(x) = sum_a c_a e^{lam_a x} (finite, |lam_a| <= l_0, any signs), E_M q > 0, t = sum |c_a| M(lam_a)/E_M q. For faces as in Lemma 26, E prod q(X_{f_i}) = (E_M q)^m exp(O(kappa' m)), m = number of faces, kappa' = C(t) kappa -> 0.
  *Proof.* E prod q = sum over a_1..a_m of prod_i c_{a_i} M(lam_{a_i}) exp( sum_{|Y|>=2} u_Y(lam_{a_i}, i in Y) ), where u_Y is the part of log E that depends on all charges in Y and on no others. u_Y vanishes when one of its charges is 0, so it is an integral of the joint cumulant of the charges in Y: |u_Y| <= sum over trees on Y of prod (C l_0)(e^{-c'd}+1/n^2) over the edges.
   This is a system of m "spins" a_i with the signed one-spin weight c_a M(lam_a)/E_M q of total mass 1 and total variation t, and a many-body interaction with sum over Y containing i of |u_Y| (2 e t)^{|Y|} <= C(t)(e^{-c'L}+rho) . For small right side the Kotecky-Preiss criterion holds and log of the sum is bounded by m C(t)(e^{-c'L}+rho). QED
  The order of the choices: q-list, theta, delta, then p, then L (> Cp) large and rho small, then n -> infinity.
 (ii) *A good cell.* For a finite list of (q,theta,T) and delta small there is, outside an event e^{-cn}, a cell in which all these upper bounds hold.
 (iii) *Compactness.* If the claim of the proposition were false, there would be good cells for longer and longer lists with dist(S_F,Z) > eta. A limit nu of the nu_j exists (the bounds for q=e^{lam x}+e^{-lam x} give tightness) and satisfies int q d nu <= E_M q for all q as in (i) (T -> infinity by monotone convergence).
  With q = (1-theta e^{lam x}/2)^2: 1-theta int e^{lam x} d nu + (theta^2/4) int e^{2 lam x} d nu <= 1-theta M(lam)+(theta^2/4) M(2 lam); theta -> 0 gives int e^{lam x} d nu >= M(lam). So the two moment generating functions agree on an interval, and nu is the law of the centred gas noise, a law on Z-c_0.
  But nu_j lives on Z-c_0-S_F. So the limit of S_F is an integer. Contradiction. QED
 *Correction:* the first version used elementary symmetric functions over the whole window (clustered sets, see above) and a lower bound for averages of an unbounded q.

## 3. The label under shuffling
Let F_m be the faces of W (one class suffices, or all) that are *not* changed in the step from level m-1 to m. S_{F_m} has **the same value** before and after the step (c_f is the same: the gas mean at an unchanged face is unchanged). Label at level m seen by F: nearest integer to S_F.
 At one and the same level the labels seen by F_m and by F_{m+1} agree outside an event of probability e^{-cm}: Lemma 25 with eta=1/8 and Proposition 27 with eta=1/8. So the law of the label changes per step by at most e^{-cm} in total variation: this is what SHUFFLE.md uses (G) for.
**Theorem LL(a), now without (G).** For the two-periodic weights of Berggren-Nicoletti 4.6, and for all periodic weights whose chain under urban renewal is periodic (torsion): there are c', C with
   | P_n(k)/P_n(0) : exp(-(pi (k-e).Q(k-e) - pi e.Qe)) - 1 | <= C e^{-c' n} for all |k| <= c' sqrt n.
 In the torsion case the weights at size N = n + (multiple of the period) are the same, so Theorem 1.2 is needed only for fixed weights. For other weights one needs in addition that its convergence is locally uniform in the divisor; not checked.
**So in (100), for |delta| = O(sqrt N), there are no corrections at all beyond e^{-cN}: F_2 quadratic, F_1 linear, nothing else.**
## 4. Towards (H): heights proportional to n
**Done for the two-periodic weights in TILT.md.**
Let E^{(l)} be the measure tilted by e^{l S_F}, |l| <= lam_0 n. If (D) holds for the tilted inverse K_l^{-1} in W, uniformly in |l| <= lam_0 n, then sections 1-3 apply to E^{(l)} and give P^{(l)}(labels disagree) <= e^{-cn}. With l chosen so that k is the typical label, P(disagree, label k) <= e^{-cn} E e^{l S} e^{-lk+...}, which is (H) if E e^{lS} is not much larger than e^{lk}P(k); the masses of the neighbouring labels are comparable, so this follows by induction in k.
 So (H) reduces to **one statement: exponential decay of the inverse Kasteleyn matrix in the gas region, uniformly under tilts l <= lam_0 n.** Theorems JJ, KK say that this is the right picture (the gas regions persist). Not proved.
## Hostile read (23 December 2026)
 * **The step.** Checked exactly (step_exact.out; random weights, n=4, 6, 7, 25 faces, the characteristic function at 5 points): at unchanged faces the law of the height is the same at levels m-1 and m to 1e-14, with the sign convention exchanged (the step exchanges the colours of the vertices) and a deterministic constant; at changed faces it differs by .08 or more.
 * Gap in the proof of Lemma 25: closed (variances instead of means).
 * Error in Lemma 26 / Proposition 27 (clustered charges): corrected with cells.
 * Theorem 1.2 is used for window averages; Berggren-Nicoletti average over mesoscopic sets in the facet, which gives the same label.
## Points for a referee
 1. (D): decay in W up to e^{-cn}, in one gauge for the whole window.
 2. (L): the decay of K_A^{-1} for |A| <= a_0 (Neumann series in a weighted norm; a_0 small), and the statement for higher cumulants.
 3. Lemma 28: the tree bound for joint cumulants of the charges (exponential decay with the length of the shortest tree) under potentials |A| <= a_0; it is the standard estimate for determinantal processes with an exponentially decaying kernel, applied to currents, but it is quoted and not proved here.
 4. The boundary height at unchanged faces for general periods.
