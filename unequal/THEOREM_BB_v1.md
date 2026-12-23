**SUPERSEDED by THEOREM_BB.md. Kept for section 6 (tests) and as a record.**
# The law of the two gas heights: candidate proof
Notation and results of THEOREM_AA.md. STATUS: written and read critically once by its author (section 6 contains corrections to sections 3-5). Earlier arguments for this statement in KERNEL2.md had errors. Treat it as a candidate proof until somebody else has read it.

**Statement (Theorem BB, candidate).** Fix tau, a shape beyond the threshold, and for j = 1, 2 a face f_j near N x_j, where x_j is a suitable point of the gas region G_j (near one of its cusps, section 2). There are l_0 > 0, functions C_1, C_2 (depending on the local position of the f_j in the lattice, not on N otherwise) and integer vectors m_N with, for complex l = (l_1,l_2), |l| < l_0,
   E e^{l.(h(f_1),h(f_2))} = C_1(l_1) C_2(l_2) e^{l.m_N} Th_{S,l}(z_N)/Th_S(z_N) + o(1),   z_N = (-t+NH, -t-NH),  Th_{S,l}(z) = sum_k e^{l.k} exp(-(k+z)^T Q (k+z)/2)
 (up to the orientation of h). So the finite-size part is a two-dimensional discrete Gaussian with matrix Q and shift z_N. Generating functions near 0 determine limits in law.
 Evidence independent of the proof: registered blind test (blind2.out), three shapes, total variation error .001-.002.

## 1. Twisted objects
K_l = K with weights e^{+-l_j} on a cut from f_j to the boundary; E e^{l.h} = det K_l/det K. The cuts can be moved by gauge changes, so K_l^{-1} is the same as an *equivariant* inverse on the cover X~ of X = hexagon minus {f_1,f_2}: a function of b in X~ which is multiplied by e^{+-l_j} on a turn round f_j, and satisfies K P = delta at the lifts of w with the corresponding factors.
 Kernel: kappa_l = [Th_{S,l}(z+D)/Th_{S,l}(z)] h h/Th_odd(D). The integrand is as in Lemma 1 of AA, but has a multiplier e^{+-l_j} along O_j. Cycles for zeta (and eta) are cycles with values in this local system. Residue at zeta = eta: 1 on the branch D = 0, e^{l.n} on the others; the residue f_{b,w} lives on the base curve E.

## 2. A crossing segment in each gas region
**Lemma 1.** The closure of G_j contains at least two cusps of the arctic curve at which two maxima of F_x on O_j and the minimum between them merge.
*Proof.* Outside G_j the maximum of F_x on O_j is unique and its position has winding number 1 round G_j. So inside G_j the set sigma = {the two maxima have equal values} is not empty (otherwise the position of the global maximum would extend continuously over the disc G_j, winding number 0). On sigma the gradient of the difference is l(th_1)-l(th_2) != 0 (l is injective on the oval), so sigma is a 1-manifold and contains no closed curve (inside it the difference would have a critical point). Its ends are on the boundary of G_j, where a maximum merges with a neighbouring minimum.
  If this maximum has the same value as the other one, the minimum, being adjacent to both, has the value of both; two neighbouring critical points with equal values coincide. So all three merge. QED (Two per gas region in all 320 regions computed, cusp.out.)
**Lemma 2.** Near such a cusp x_c (position th_c on the oval) let ell be the segment {x_c+eps u+beta delta} in G_j, delta.l''(th_c) = 0, u pointing into G_j. For small eps there is kappa > 0 with c-(x)-c+(y) <= (1-kappa) d(x,y) for x,y in the closure of ell, d(x,y) = max_{O}(F_x-F_y). ell meets sigma once.
*Proof.* Order of the zero of dF at th_c is exactly 3 (there is at least one further minimum on O_j, and dF has at most 4 zeros there), and l', l'' are independent (strictly convex hole), so near th_c the family is the versal one: F = -A(th-th_c)^4+a(th-th_c)^2+beta(th-th_c)+..., A>0, a ~ eps on ell.
  For y in ell, {F_y > c+(y)} is one interval J_y; it does not contain the maximum th_*(x) of F_x that lies on the side of the lower maximum of y: that side is th <= th_c-(a/6A)^{1/2} (say) and J_y begins at a point >= th_c-(a/6A)^{1/2}. So F_y(th_*) <= c+(y) and F_x(th_*) >= c-(x), and c-(x)-c+(y) <= F_x(th_*)-F_y(th_*) = (x-y).l(th_*).
  x-y is a multiple of delta; delta.l' != 0 near th_c, so |delta.l(th_*)| stays below the maximum of +-delta.l over the oval by a factor 1-kappa. QED
 *Check* (cusp.out): largest ratio .399, .325, .161, .115 (eps=.01) and .447, .403, .260, .203 (eps=.03) for tau = .3, .5, 1, 1.8; 1280 segments, all admissible. (The entries "2 swaps" or "0 swaps" there come from the numbering of the maxima at the end of the grid.)
 Choose x_j = the point of ell on sigma. **Weight.** phi = c+ outside G_1, G_2. On ell and a neighbouring parallel segment ell': c- <= phi <= c+, strict inside G_j, with phi(x)-phi(y) <= (1-kappa/2) d(x,y): exists by Lemma 2 (phi(x) = inf_y [c+(y)+(1-kappa/2)d(x,y)] and the corresponding sup, mean of the two).

## 3. Small solutions and the canonical class
Fix a column w at y. For b away from w consider the functions u(b) with K u = 0 of the form  dbl(tau,d) + local, tau a twisted cycle for zeta, d the cycle of the component Q_k(y) at the level c-(y) with the branch 1 at the critical point of y, local = combination of the integrals of f_{b,w} round the al_l and over the closed vertical loop V of E.
 dbl(tau,d) is defined with tau and d disjoint; changing the way they are linked changes u by a local term. *Minimal linking*: move tau to its lowest-cost position (F_x >= u_0) and d to F_y <= c-(y). The residues give a chain C on E with constant coefficients on its components. The coefficients of the local terms are chosen such that the total chain has intersection number 0 with every dual class of AA, Lemma 10 (arcs of the outer oval between two poles of f inside {H > h}, the inner oval if it is inside {H > h}), h = c-(y)-u_0.
**Lemma 3.** Such a choice exists; it is unique for the classes present. With it u = O(poly e^{N(c-(y)-u_0)}). The rule is additive in tau.
*Proof.* The pairing of the local functions with the duals is triangular: the integral round al_l pairs with the arc (+-1) and not with the oval, V pairs with the oval (+-1). C is antisymmetric under conjugation also in the twisted case (conjugation fixes the ovals pointwise, so it preserves the multipliers), which kills all other classes as in AA. Pairing 0 for all duals means that the total chain can be moved into {H <= h}. Additivity: the conditions are linear, and lowering h' < h only for classes with H between h' and h, see Lemma 4. QED
**Lemma 4 (canonical coset).** For x in X~ with x != lifts of y let A_x be the set of these u with tau = the boundary of the component P_i(x) at the level c+(x), branch 1 at the critical point of x carried along a path, minimal linking, modulo solutions that are O(e^{N(phi(y)-phi(x)-g)}) near x for some g > 0. Then:
 (a) A_x does not depend on the admissible label i, nor on the side on which the contour passes an oval O_j whose maximum is above c+(x).
 (b) Each x has a neighbourhood with an element u that belongs to A_{x'} for all x' in it.
 (c) A turn round f_j multiplies A_x by e^{+-l_j}; a turn round x=0 does nothing.
 (d) For x near y, y not in a gas region, A_x contains dbl+g, g the decaying local kernel: K u = delta_w.
 (e) If y is not in G_j, then every class is small for x in the interior of G_j: A_x = {small solutions}.
*Proof.* (a) Two admissible labels differ by the boundary of the merged component P', which can be moved up to the next level (lambda or the maximum of the oval it touches) > c+(x); by Lemma 3 (additive, and with the coefficients fixed for all classes with H > h-delta', as in AA Lemma 10(c)) the difference is small. The two sides of O_j differ by (e^{+-l_j}-1) times the loop through the maximum of O_j, minimally linked: level max F > c+.
   *Here the earlier argument went wrong*: with the linking kept fixed, this difference contains (e^l-1) times the integral of f over V, of order 1 near the diagonal. That integral is itself a solution of K u = 0, and minimal linking removes it. No condition of the type (T') is needed.
  (b) The contours and the intersection numbers vary continuously. A class whose level is > c+ at x may come close to c+ nearby; the corresponding coefficient is then the one fixed on the closed set where the level is <= c+; a locally constant function on a closed set extends to a neighbourhood. The same for the local coefficients on the closed set {nu(x,y) >= h}, and for the label on {lambda <= c+}.
  (c) The branch is carried by the critical point: x -> c(x) is a homeomorphism from the liquid region to S_+ without the ovals (c_0 for x=0), so a turn round G_j is a turn round O_j, multiplier e^{+-l_j}; near x=0 it is a turn of s round 0, which encloses no oval, and the sign of the root is compensated by (phi'')^{-1/2} (AA, Lemma 8).
  (d) g is O(e^{N(c(y)-c(x))}/r) (AA, Lemma 9(c), valid at any liquid point), so it has minimal linking wherever a dual class is present, and minimal linking is unique there.
  (e) all levels of cycles at x in G_j are >= c+(x) > phi(x), and c-(y) <= phi(y). QED

## 4. The approximate inverse
**Columns.** y outside the gas regions and |y| >= eps': cover the closed hexagon, without small discs round 0 and x_1, x_2, by finitely many balls with constant elements as in Lemma 4(b), equivariantly; near the sides x_i = -a_i the element is the circle round p_i (AA, Lemma 2 and Prop. 3), so the sides cost nothing. By compactness the balls can be taken such that y has distance >= const from all interfaces. On an overlap two elements differ by a small solution. A partition subordinate to the cover gives P_l(.,w).
 By (e), near x_j all elements are small and any choice will do; e.g. 0 within a small disc round f_j.
 y in ell or ell': inside G_j the local gas kernel g, with its cut (factor e^{+-l_j}) along the other segment; P_l = g inside a neighbourhood of the segment in the closure of G_j, and outside G_j the coset is {small} as well, because c-(y) < phi(y): continue by the element that agrees with g near the end points of the segment, resp. by 0 where g is small.
 |y| < eps': as in AA with kappa_l: the explicit kernel T, the local kernel g for r < N^{1/3}, and the amplitude A_w outside. Lemmas 8, 9 of AA hold for kappa_l, since only h(zeta)h(eta)/Th_odd(D) matters at c_0 and at the diagonal.
 |w-f_j| < R: the exact columns K^{-1}(.,w).
**Error.** In the weight phi (norm as in AA): interfaces of small solutions: O(e^{-gN}) poly. Cut of g along ell' for a column on ell (and conversely): |e^{l_j}-1| e^{-N d(x,y)}, weighted e^{-N(kappa/2)d(x,y)}; rows and columns at distance r, r' from f_j on different segments have |b-w| >= const max(r,r'), so this is O(e^{-const R}) for r' > R. Rows near f_j of far columns: small.
 Exact columns: (e^{l_j}-1) K K^{-1} on the cut: O(|l|) C(R). Disc: O(N^{-1/3}).
 So first R large, then |l| small, then N large: the norm is < 1/2, K_l^{-1} = P_l(1+E_l)^{-1}, analytic in l.
 The rows form a fixed finite set of lines (two families, interchanged according to the column) plus the disc.

## 5. Trace
d/dl_1 log det K_l = sum over the edges of the cut 1 of K_l K_l^{-1}. Let the cut run from f_1 through ell to the boundary of G_1 and on to the boundary of the hexagon, away from 0. The correction P_l E_l(1+E_l)^{-1} on the cut: from the disc and rings O(N^{-2}) poly log per edge (the ring entries are O(N^{-3}) for each of N^2 rows, times |P_l| = O(1/N)); from the lines O(e^{-gN}); near f_1 a local contribution which depends on l and on the local lattice only, up to e^{-const N}.
 The main part: near the diagonal the entry of P_l is independent of the choices up to e^{-gN} (Lemma 4), and Fay's identity telescopes it (Theorem H, step 6). At a point x of the cut the telescoped function is, up to terms of order 1/N and terms without l,
   R(x) = (1/2 pi i) int_{gamma(x)} [ N omega + sum_m d_{z_m} log Th_{S,l}(z) nu_m + ... ],
 gamma(x) = path from conj c(x) to c(x), symmetric; it comes from the double pole at zeta = eta. It is continuous along the cut. At f_1 it is a closed loop V_1 crossing O_1; at the boundary of the hexagon it has shrunk to a loop round poles: residues N a_k, integers, and no contribution of nu_m. Two choices of the path of c(x) from O_1 to the outer oval differ by turns round poles or round O_2; the doubled curve round O_2 is homologous to 0.
 With int_{V_1} nu_m = 2 pi i (Q^{-1})_{1m} and  -(Q^{-1} grad_z log Th_{S,l}(z))_1 = <k_1>_l+z_1 = d_{l_1} log Th_{S,l}(z)+z_1  and (1/2 pi i) int_{V_1} N omega = NH, the derivative is, up to orientation,
   d_{l_1} log Th_{S,l}(z_N) + c_1(l_1) + integer + (terms without l and N) + o(1).
 The coupling of the local contributions at f_1 and f_2 is exponentially small, so c_1 does not depend on l_2. The same for l_2. Integrate from l = 0. End of the candidate proof.

## 6. First hostile read
**Numerical test of the main consequence** (excess.out, sizetest.out). If section 4 is right, |K_l^{-1}(b,w)| <= C(l) e^{N(c(y)-c(x))} for liquid x,y, uniformly in N, also for columns on the pieces where the old argument had bad terms. If those terms were real, the left side would exceed this by e^{N excess}, excess(y) = max_x [nu(x,y)-(c(y)-c(x))] = .19 to .36 at the points used.
 Exact twisted inverses, tau=.4, sides (1,1,2), l=(1,-1), largest value of |entry| e^{-N(c(y)-c(x))} over all liquid b:
   column at        N=18 (l=0 / twisted)  N=24          N=30          a bad term at N=30 would give
   bad piece .95    .67 / .67             1.38 / 1.45   1.26 / 1.26   1.2e3
   bad piece 1.1    .67 / .67             1.67 / 1.70   1.56 / 1.56   1.7e3
   bad piece 2      1.78 / 1.79           1.00 / 1.03   .64 / .64     1.0e3
   good piece       1.91 / 1.92           1.01 / 1.05   .82 / .82     8e4
   near the centre  1.54 / 1.54           .63 / .63     .63 / .63     7e2
   other            .79 / .79             1.42 / 1.46   1.40 / 1.40   7e4
 So the bound holds with the untwisted constant. This tests the conclusion, not each lemma. Solver checked by a second solve in reversed order; N=36 is beyond its range (the untwisted columns fail too, sizetest.out) and not used.
**Simplification of Lemma 3.** K annihilates beta_b(u) for every single u. So every integral over FIXED chains, with or without end points and whether or not the chains cross, solves K u = 0:
  - the double integral over the fixed, crossing level curves of tau and d (the pole 1/(zeta-eta) is integrable there) is a solution of size <= poly e^{N(c-(y)-u_0)} at once;
  - so are the integrals of f_{b,w} over fixed arcs.
 A delta arises only from the b-dependence of a chain (the cone term, or the end points of the local kernel). Hence the small solutions needed for the jumps exist trivially: for two labels i, j take the double integral over dP'(level u_0) x dQ_k. The intersection numbers are needed for one purpose only: to see that an element that is good at x stays good along a path (4(b)).
**Omission: columns y inside G_j** (on ell, ell'). Target for the total local chain at x: kappa_0(x) V, where kappa_0(x) in {0,1,-1} is the coefficient in the untwisted case (AA, Lemma 10(b)), times the sheet factor, which jumps only on the other segment. kappa_0 = 1 near y, and = 0 outside G_j.
  Untwisted: P_{ik}(.,w) is one exact function, bounded by e^{Nh}+|kappa_0| e^{N nu}; so kappa_0 can change only where nu <= h. That is a statement about F_x, F_y alone and does not contain l. So the same target is consistent in the twisted case. "Continue by 0" in section 4 is to be read in this way.
**Coinciding levels** (4(b)): if lambda(x) = max F_j = c+(x) at an isolated x, the class is fixed by the quadrant where both are <= c+; in the neighbouring quadrants one or both choices become free, and they contain this one. No conflict.
**Trace, precisely.** (i) In the liquid part the telescoped function is R(x) + a universal constant + o(1): two saddles at the same point with a double pole give a number of order 1 that does not depend on N, x or the element. It cancels between neighbouring pieces of the cut. (Section 5 said "up to 1/N", which is wrong.)
  (ii) The chain of an element may contain extra closed loops V with coefficients like e^{l}-1, compensated by local terms. In the telescoped sum they contribute a constant to each piece, which cancels between the two ends of that piece. So only the motion of the end point c(x) counts, and int nu_m over the swept path, doubled, is int_{V_1} nu_m.
  (iii) Corrections in the liquid part: an entry of E for a column at distance >= const from the disc is O(N^{-3}) (relative N^{-2}, size N^{-1}) in the gauge, |P_l| = O(1/N), N^2 rows: O(N^{-2}) per edge, O(1/N) for the cut. At the arctic curve the entries are larger by powers N^{1/3} on N^{1/3} edges: still o(1).
**Result of this read:** no fatal error; one omission and one wrong estimate repaired. This is my own read, directly after writing.
## 7. Still to be done
 1. One continuous text with these changes, and a second read of Lemma 4 with the counts for twisted chains written out.
 2. Other gas points: the statement is for x_j near a cusp. For other points of G_j one needs a curve through them on which the inequality of Lemma 2 holds.
 3. A test of the trace formula away from cusps is contained in the blind test: there f_j was the *centre* of the gas region, and the law held.
**What happened to the earlier conditions.** (T), (T'), Lemma K, the weights on "bad" interfaces: not needed if Lemma 4(a) is right. (J1) concerns the local statistics at arbitrary gas points and is not used here.
 A first idea in this session, that the two pieces of P' n Q are connected (so that no term arises), was tested and is false: 0 of 113 (connect.out).
