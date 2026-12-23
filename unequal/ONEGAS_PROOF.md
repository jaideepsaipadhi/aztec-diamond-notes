# Theorem FF: the height law for every hexagon with one gas region
Candidate proof, read only inside the project. One-angle class, any tau > 0, fixed shape a (three different sides allowed), hexagon with half-widths N a. This file goes through THEOREM_BB.md section by section; "BB n" = its section n. Lemmas 12, 14: ONEGAS_ALL.md.
**(S)** F = sum a_k log|Eh(p_k,.)/Eh(q_k,.)| has six sign changes on the inner oval O of the double cover.
**Theorem FF.** Assume (S). Let f be a face near N x_1, x_1 a fixed point of the gas region G. Then for all complex l in a compact set
   E e^{l(h(f)-m_N)} = C(l) Th_{l'}(z_N)/Th_0(z_N) + O(e^{-kappa N}),  z_N = -t+(1/2) sum_k(p_k-q_k) N a_k (mod 1), l' = +-l,
 C entire, depending only on the local position of f. So the height is a local gas field plus an independent discrete Gaussian (Theorem M).
 (S) cannot be dropped: past the threshold a second gas region appears and the law is that of THRESHOLD.md / THEOREM_BB.md.

## A. Two additions to Lemma 14
**A1 (strictness for every path).** In Lemma 14, c(y)-c(x) < d-length for *every* path with interior in G.
*Proof.* If a' = a, equality forces l(th_a).dx = d(dx) all along, so th_a is the support point of the direction; moving in the direction for which th is the support point keeps the critical point at th. So the direction and th_a are constant, the path is a segment, and x, y are boundary points with the same double critical point th_a. But th determines the boundary point (two linear equations F'+x.l' = F''+x.l'' = 0). So x = y. The same for b' = b.
 Otherwise equality forces V_a(p) = V_{b'}(p) wherever V_a(p) >= V_{b'}(p). These p contain no interval: there th_a and th_{b'} would both be the support point mod 1, which gives a multiple zero of F as in Lemma 14. On the remaining open set each point is short or long; near x it is not long, near y not short. So there is a p* which is a limit of short and of long points.
  Short points have all zeros of F at levels >= V_{b'}, long points at levels <= V_a. In the limit all six zeros lie on the level c_0 = V_a(p*) = V_{b'}(p*) of F_{p*}. This level set has four points: a, b' and the two ends of the arc. Contradiction. QED
**A2 (the weight; replaces the sketch of Corollary 15).** There are phi on the closed gas region and kappa > 0 such that phi = c on the boundary, near the boundary phi lies strictly between the two values that merge there, and in the interior phi(x')-phi(x) <= (1-kappa_w) d-length at distance >= w from the boundary.
*Proof.* In a collar of width w_1 put phi = (V_a+V_b)/2, near a cusp (V_a+max(V_b,V_B))/2 or its dual. The gradient is the mean of two different points of the strictly convex curve l; so inside the collar the inequality holds with some kappa_w, at distance >= w.
 Let x, y be at distance w < w_1 from the boundary and take a path between them in G that leaves the w_1-collar. Moving the ends to the boundary changes the path length and c by O(w) in a way that cancels up to O(w^{3/2}) (V_a changes by l(th_a).dx and V_a-V_b = O(w^{3/2})). By A1 and compactness (paths of bounded length which leave the w_1-collar; the limit contains an interior piece, and boundary pieces satisfy the inequality without strictness) the loss is at least some m(w_1) > 0.
  For w small, phi(y)-phi(x) <= (d-length) - m(w_1)/2. Paths inside the w_1-collar are covered by the explicit formula. So phi(x) := min over y at distance w from the boundary of phi(y)+(1-kappa) d-length(y -> x) extends phi. QED

## B. BB section by section
**BB 1 (local kernels J).** Lives on E, does not know the shape. Unchanged.
**BB 2 (master formula).** The double cover C/(2Z+i tau Z) replaces S: two sheets over E, one inner oval O of length 2, no branch point. kappa_l = Th_l(z+(eta-zeta)/2)/(Th_l(z)Eh(zeta,eta)), one pole at zeta = eta, multiplier e^{+-l} (and the sign of Eh) along O. Lemma 1 of AA is step 1 of Theorem X. Prop. 2 is unchanged.
**BB 3 (levels).** Corollary 13: liquid x has the saddle c(x) in the open annulus and two maxima and two minima on O. lambda(x) is replaced by M(x) (lower maximum on O) for the p's and by m(x) (higher minimum) for the q's. m < M always.
 *Cycles A(x).* Two arcs through c(x) in {F_x > c(x)} between q's differ by cycles and arcs in {F_x >= u}, u > c(x): the next merger of the q's above c(x) is at the level m(x), if m(x) > c(x); a loop round O exists only above the highest minimum. So the choice is free where m(x) > c(x) and forced where m(x) <= c(x), a closed set. Dually for B(y) with M. This is the case distinction of BB with m, M in place of lambda.
 *Transport.* As x goes once round G, the double critical point th runs once through O (length 2): factor e^{+-l}. The sign is +: the orientation of the chart arcs alternates and changes three times, and Eh changes sign once under u -> u+2. (This is the sign bookkeeping of Theorem H, step 2; for l = 0 the transported element is the same.) There is no branch point, so no turn round x = 0.
 *Lemma 3.* In G: A2. Frozen: unchanged.
**BB 4 (good elements).** A crossing can leave through an oval at a common critical point p_0 of x and y. p_0 is a point of the double cover, and it determines x when p_0 is a double critical point; the argument of BB applies. Points x in G beyond the collar: 0 is good. In the collar the elements coming from outside are <= e^{N(c-(y)-V_a(x))} with V_a(x) > phi(x): small. Unchanged otherwise.
**BB 5 (approximate inverse).** Item 3 (disc round x = 0) disappears. With it go all errors that were only powers of N: the good elements satisfy K E = delta exactly, errors come only from the interfaces of the partition (e^{-gN}) and from the cutoff circles of gas and frozen columns (e^{-kappa' r_1}, r_1 = r_0 N at distance > const N from f).
 So for l = 0: ||E|| <= e^{-kappa N}. For l != 0: columns near f as in BB (exact columns for |w-f| < R, then Neumann series), giving a part that depends only on l and the local lattice, up to e^{-kappa N}.
 *Local statistics:* K^{-1} = Phat + O(e^{-kappa N}) in the weight.
**BB 6 (trace), exact version.** Take a cut from f to a side. Divide it into finitely many pieces; on piece r one fixed element E_r = E_{A_r,B_r} is good near the diagonal. On a piece Fay's identity K(w,b) beta_b(zeta) omega_w(eta) = H_{n}-H_{n+1} telescopes the sum exactly. At a division point n_r the terms of E_{r-1} and E_r with the same H_{n_r} combine: the two pairs of contours are deformed into each other, up to cycles with small levels.
  During the deformation the crossing p moves along a path gamma_r on the cover. H has a simple pole at eta = zeta, so has kappa_l; the residue of the double pole is an integral over gamma_r of (1/2 d_v log Th_l(z) + terms without l). Adding up, the paths gamma_r and their mirror images form a vertical loop from O through the outer oval back to O, of length i tau. So the l-dependent part is (tau/4 pi) d_v log Th_l(z) = -(<k>_l+z), exactly, as in Theorem H, steps 6-7.
  The first term, at the end of the gas part of the cut, is 0: there the element is J, without l. The last one vanishes at the side (no pole). No saddle point expansion is used, and the error is O(e^{-kappa N}).
 Integration in l near 0, then all l by Theorem L (its steps 1-5 use only the approximate inverse, convexity and three circles). QED

## C. Points a referee should look at first
 1. A2: the compactness statement for paths (bounded length is no restriction, because minimal paths have bounded length).
 2. BB 6, exact version: that consecutive elements can be deformed into each other without a crossing leaving through an oval except at small level. This is Lemma 4 / Corollary 5 of BB on the diagonal.
 3. Corners and cusps of the arctic curve are treated only through compactness.
 4. This rests on THEOREM_BB.md, sections 1, 2, 4, which nobody outside has read.

## D. Tests
 * Lemma 14: ONEGAS_ALL.md.
 * The law outside the range of all earlier proofs: ff_test.md, registered at 77441b4: 8 shapes with three different sides and Phi_3 < 0 < F(th), 3 values of t, exact determinants: PASS in all 24 cases. Error 2.6e-7 to 1.4e-2, and between .32 and .55 times p_1(t) = W_1 Th(z+1/2)/Th(z), the probability of one path through the narrowest place.
   So the finite-size error is the first term of the threshold law. The reflected orientation is wrong by .11-.18 at t = .05.
