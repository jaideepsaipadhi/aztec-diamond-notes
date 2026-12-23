# Hexagons with two gas regions: inverse Kasteleyn matrix, local statistics, and the law of the two heights
Second version, written around the local kernels J(p). It replaces THEOREM_BB_v1.md and section 3-5 of THEOREM_AA.md. Setting, notation and Lemmas 1, 7, 8, 9, Prop. 3 are those of THEOREM_AA.md.
STATUS: written, read by its author while writing; nobody outside the project has checked it. Points to check first: section 7.

**Theorem AA'.** Beyond the threshold, fixed tau, shape: K^{-1} = Phat (1+E)^{-1}, ||E|| = O(N^{-1/3}) in the weight phi (section 3). Local statistics converge: liquid measure at every liquid point (x=0 included), gas measure at every point of the open gas regions, frozen elsewhere, off the arctic curves. *No condition (J1).*
**Theorem BB.** Let f_1, f_2 be faces near N x_1, N x_2 with x_j any fixed points of the open gas regions G_1, G_2. For complex |l| < l_0 (and, by the end of section 6, for all l)
   E e^{l.(h(f_1),h(f_2))} = C_1(l_1) C_2(l_2) e^{l.mu_N} Th_{S,l}(z_N)/Th_S(z_N) (1+o(1)),   z_N = (-t+NH,-t-NH),  mu_N real,
 C_j depending only on l_j and on the local position of f_j in the lattice. *Any gas points, no cusp condition.*

## 1. The local kernels J(p)
f = f_{b,w} = beta_b omega_w du on E; zeros at al_l with w_l > b_l, poles at al_l with w_l < b_l; H = log|f| = N sum (y-x)_l log|E(al_l,.)|+O(1).
**Definition.** p in the closed upper half of E. J(p;b,w) = (1/2 pi i) int f from conj p to p, over a path symmetric under conjugation which crosses the outer oval at a zero al_l of f (if there is none: b = w+e_i+e_j, cross at the third al_l; b=w+2e_i: anywhere).
**Lemma 1.** (1) J is well defined. (2) K J(p;.,w) = delta_w for every p. (3) |J(p;b,w)| <= C (1+|b-w|) |f(p)|. (4) dJ/dp is f: for a path from p to p', J(p')-J(p) = (1/2 pi i)(int_p^{p'} f + mirror image). (5) On the inner oval J does not depend on p; call it J_V (integral over a closed vertical loop, the gas kernel); |J_V| <= C e^{N nu}, nu(x,y) = min over the inner oval of sum (y-x)_l l_l = -d(x,y).
  On each arc of the outer oval between two al's it is constant, and bounded by the minimum of |f| on the arc.
*Proof.* (1) Two paths in the upper half differ by a turn round the inner oval, which contributes the integral over the inner oval minus its mirror image, 0. If f has two zeros, crossing at the one or the other differs by the integral round the single remaining pole, which is 0 (sum of residues). (4) is clear, (5) follows.
 (2) These are the kernels A^{u_0} of Boutillier-Cimasoni-de Tiliere (Kenyon-Okounkov-Sheffield in genus 0): the b-dependence of the path is through a sector, and the only row in which the three paths cannot be chosen equal is w, where the difference is a residue, 1.
 (3) Every component of {H < H(p)} in the upper half contains a zero of f on the outer oval (maximum principle). So the path can be taken inside {H <= H(p)}. QED
 *Check* (jkernel.out; tau = .4, .65; six points p, two of them on the inner oval; |b-w| <= 12): off-diagonal rows 1e-5 and 2e-11 relatively, diagonal value 1.000000, |J| <= .37 |f(p)| resp. .84 |f(p)|, (4) to 2e-7, (5) to 2e-9. (tau=1 did not finish.)

## 2. The master formula
Twisted kernel kappa_l as before (multiplier e^{+-l_j} along O_j); G = beta_b(zeta) e^{-N int omega} kappa_l(zeta,eta) e^{N int omega} omega_w(eta).
A cycle A for zeta: A = A_+ minus its mirror image, A_+ a combination of oriented arcs in S_+ minus {c_0} with a chosen branch, whose ends lie on the ovals or at the poles q_k (where e^{-N int omega} vanishes). B for eta: the same with ends on the ovals or at the p_i. n_p in Z^2 = the relative branch at a crossing p of A_+ and B_+, eps_p = +-1 the sign, pi: S -> E the projection.
   **E_{A,B}(b,w) = (2 pi i)^{-2} intint_{A x B} G d zeta d eta + sum_{p in A_+ cap B_+} eps_p e^{l.n_p} J(pi(p);b,w).**
 (The pole at a crossing is integrable.)
**Proposition 2.** (a) K E_{A,B} = (sum eps_p e^{l.n_p}) delta_w.
 (b) E_{A,B} does not change if A_+, B_+ are moved in S_+ minus {c_0}, the ends sliding on the ovals between the poles, as long as no crossing leaves through an oval. If a crossing leaves through a point p_0 of an oval, E changes by -+e^{l.n}J(pi(p_0)).
 (c) If F_x >= u on A_+ and F_y <= v on B_+, then |E_{A,B}| <= poly(N) e^{N(v-u)}.
*Proof.* (a) K annihilates beta_b(zeta) for every zeta; Lemma 1(2). (b) Moving a contour changes the double integral by the residue: the integral of e^{l.n}f over the path of the crossing (and its mirror image). By Lemma 1(4) this is the opposite of the change of J. (c) The double integral is clear; at a crossing |f(p)| = e^{N(F_y(p)-F_x(p))+O(1)} <= C e^{N(v-u)}, Lemma 1(3). QED
 This proposition replaces all homology counts (Lemma H of KERNEL2.md, Lemma 10 of AA, "minimal linking" of v1). With l=0 and suitable A, B one gets the charts P_{ik} (the single term there is a J at a point of the outer oval).

## 3. Levels, cycles, weight
c+(x), c-(x), lambda(x): AA, Prop. 3. phi(x) = (c+(x)+c-(x))/2. So phi = c(x) in the liquid region, c- < phi < c+ in the gas and frozen regions, phi continuous.
**Lemma 3 (phi is Lipschitz for the local kernels).** For y in a compact part of G_j there are r_0, kappa > 0 with phi(x)-phi(y) <= (1-kappa) d(x,y) for |x-y| <= r_0, and d(x,y) >= kappa|x-y|. For y in a compact part of a frozen region of the closed hexagon (sides included, arctic curve excluded) the same with d replaced by the exponent of the frozen kernel, d'(x,y) = max over the arc of sum (x-y)_l l_l (+infinity allowed).
*Proof.* In G_j c+ is locally the value of F_x at a local maximum th_1(x) of the oval (or the minimum of two such functions), c- the value at a local minimum th_2(x): the gradients are l(th_1), l(th_2), two different points of the strictly convex boundary of the hole of the amoeba. The gradient of phi is their mean, an interior point of the hole; d is the support function of the hole. Integrate along the segment. Frozen: c+(x)-c+(y) <= (x-y).l(a(x)), c-(x)-c-(y) <= (x-y).l(b(y)), a != b; the same argument. QED
**Cycle A(x), up to small ones.** x liquid: A_+(x) = an arc through the saddle c(x), otherwise in {F_x > c(x)}, from one q to another (every component of {F_x > c(x)} contains a q). x frozen: from the local maximum a(x) on the outer oval into the interior and to a q, in {F_x > c+} except at a(x).
  x in G_j: any arc from O_j to a q through a local maximum of F_x on O_j, in {F_x >= c+(x)}. The branch is 1 at the critical point. Two arcs of this kind differ by cycles in {F_x >= u}, u > c+(x): the loop through the maximum of O_j (if the arc passes O_j on the other side; level max F_x > c+), and the double turn round c_0 (level lambda; c_0 can be passed on two sides only if lambda > c+). In G_j all these cycles have level >= c+(x) > phi(x).
 B(y): dually, through the critical point of y, in {F_y <= c-(y)}, ends at p's or on ovals.
**Transport.** Along a path of x the branch at the critical point is continued. A turn round G_j moves c(x) once round O_j: factor e^{+-l_j}. A turn round x=0 moves s(x) once round 0: the direction of steepest ascent turns by -pi (it is proportional to s^{-1/2}) and the integrand changes its sign (factor s^{1/2} in one variable): together 1.

## 4. Good elements
Fix y outside the disc |y| < eps', in the liquid region or on an arctic curve. Work on the cover X~ of the hexagon minus {f_1,f_2}.
Call a function u(b) *small at x* if |u| <= e^{N(phi(y)-phi(x)-g)} near x, some g > 0 fixed. An *element* is E_{A,B(y)} plus a combination of J_V and of the kernels J of arcs of the outer oval. It is *good at x* if near x it equals E_{A(x),B(y)}, in the position of section 3, up to functions small at x.
**Lemma 4.** Every x != y (lifts), x != 0, has a neighbourhood on which one element is good. The element E_{A(y),B(y)} is good on a ball round y and satisfies K E = delta_w there.
*Proof.* Move A(x) into {F_x >= c+(x)+2delta} outside a neighbourhood of the critical point, and B(y) into {F_y <= c-(y)-2delta} outside a neighbourhood of its critical point. For x' near x the cycle A(x) is admissible for x' after a small change, by section 3 up to cycles of level > c+(x') + const, which give small functions by Prop. 2(c).
  If some level equals c+(x) (lambda or max_{O_j} F_x), the choice between two arcs is forced on the closed set where it is <= c+ and free elsewhere; keep the forced one in a neighbourhood. (If both coincide at a point, both choices are kept.)
  By Prop. 2(b) the element changes during the small change only if a crossing leaves through an oval, by J at a point p_0. There F_x >= c+(x)+delta or F_y <= c-(y)-delta (or both), except if p_0 is the critical point of x and of y at the same time, both on the oval: then x and y are both frozen or both gas or arctic. y is liquid or on an arctic curve; if both are arctic with the same critical point p_0, then l'(p_0) and l''(p_0) are orthogonal to x-y, so x=y.
  So |J(p_0)| <= e^{N(c-(y)-c+(x)-delta)}, and c-(y)-c+(x) <= phi(y)-phi(x): small.
  Near y: A(y), B(y) cross exactly once, at c(y), because F_y > c(y) on the one and < c(y) on the other. For x near y the same arcs, corrected near c(y), serve as A(x): no crossing comes near an oval. For y on an arctic curve take the arcs of a liquid point near y. QED
**Corollary 5.** On the intersection of two such neighbourhoods the two elements differ by a small function. For x in G_j or in a frozen region everything good is small (c-(y)-c+(x) < phi(y)-phi(x)), so 0 is good there; in particular near f_j.
 By compactness (y in a compact set, x outside a ball of radius delta_0 round y and outside |x| < eps'') finitely many neighbourhoods and one g > 0 suffice, for all y at once (all inequalities are strict and open in y). At the sides of the hexagon the element is one with A = a circle round p_i, which vanishes beyond the side (AA, Lemma 2).

## 5. The approximate inverse P_l and the error
Columns, y = position of w:
 1. y liquid, |y| >= eps', or within a small distance rho of an arctic curve: good elements on the pieces of an equivariant partition; E_{A(y),B(y)} on the ball round y; near x = 0 the expression psi of AA, Lemma 8 (amplitude int_B kappa_l(zeta,eta)... d eta).
 2. y in a gas region or a frozen region at distance >= rho from the arctic curves: P_l(b,w) = J_V(b,w) (gas), J of the arc between a(y) and b(y) (frozen), for |b-w| < r_1, and 0 beyond. r_1 = min(r_0 N, |w-f_j|/2). No contour of the genus 2 curve is needed.
 3. |y| < eps': as in AA, section 4, with kappa_l: local kernel J(c(y)) for |b-w| < N^{1/3}, the explicit kernel T, and beyond |x| > M eps' the integrals of beta_b e^{-N int omega} A_w over A(x), with the elements of section 4 (the points c_0, c(y) are passed together; loops round them have level lambda(x)-O(|x||y|^2) > c+(x)).
 4. |w-f_j| < R: the exact columns K^{-1}(.,w) of the untwisted matrix (only for l != 0).
In the norm sup_w sum_{w'} |E(w',w)| e^{N(phi(w')-phi(w))}:
 1. poly(N) e^{-gN} on the interfaces; O(N^{-1/2}) from the ring round 0 and the residual there (AA, section 4, items 3, 4).
 2. The cutoff circle: at most C r_1 rows, each <= C r_1 e^{-kappa' r_1} by Lemma 3, r_1 >= R/2: O(R^2 e^{-kappa' R/2}). *This is why neither (J1) nor a cusp is needed.*
 3. O(N^{-1/3}) (AA, Lemma 9; the diagonal value of J is 1).
 4. |e^{+-l_j}-1| C(R).
 For l=0 (no item 4, r_1 = r_0 N): ||E|| = O(N^{-1/3}). For l != 0: first R large, then |l| small, then N large: ||E_l|| < 1/2. So K_l^{-1} = P_l(1+E_l)^{-1}, analytic in l.
**Proof of Theorem AA'.** All entries satisfy |Phat(b,w)| <= poly(N) e^{N(phi(w)-phi(b))} (Prop. 2(c); Lemma 3 for 2.), and near the diagonal or at a fixed distance from w the local kernels. K^{-1}-Phat = -Phat E(1+E)^{-1}. For b, w near a fixed point x and rows of type 1, 2 the terms are exponentially small in the gauge; rows in the disc contribute O(N^{-c}) (for x = 0: sum over the disc of 1/|b-w'| times the bounds of 5, 6 in AA: O(N^{-1/3} log N)). Phat converges to J(c(x)), J_V, or J of the arc. QED

## 6. The trace
d/dl_1 log det K_l = sum over the edges (w,b) of a cut from f_1 to the boundary, +-K_l(w,b) K_l^{-1}(b,w); take the cut away from x = 0 and from f_2.
 - Correction P_l E_l(1+E_l)^{-1}: exponentially small from interfaces; from the ring and the disc O(N^{-2+o(1)}) per edge, o(1) in total; near f_1 from item 4: a function of l_1 and the local lattice, up to exponentially small terms (the influence of f_2 has the weight e^{-const N}).
 - J(p) does not contain l. So on the cut only the double integral in item 1 depends on l. Near the diagonal, A(y) and B(y) pass the same saddle c = c(y):
     kappa_l(zeta,eta) = 1/(eta-zeta) + sum_m d_{z_m} log Th_{S,l}(z) (nu_m/du)(c) + (terms without l) + O(|zeta-c|+|eta-c|).
   The first term and the terms without l give contributions without l. The second is computed here from scratch.
   *Edge identity:* for b = w+e_i+e_j,  K(w,b) f_{b,w}(u) = -(L_i(u)-L_j(u)) + C(w,b), L_k = d/du log E(al_k,u), C independent of u, and the C's telescope along a straight cut (Fay; checked to 3e-8, edgeid.out).
   *Saddle:* with phi''= phi_y''(c), the two Gaussian integrals through c (ascent for zeta, descent for eta) give +-i 2 pi/(N phi''). So the edge contributes  (2 pi i)^{-2} (+-i) (2 pi/(N phi'')) (-(L_i-L_j)(c)+C) sum_m d_{z_m} log Th_{S,l}(z) (nu_m/du)(c).
   *Motion of the saddle:* one step of the cut changes x by (e_i-e_j)/N, and phi_x'(c)=0 gives phi'' dc = -(L_i-L_j)(c)/N. So the edge contributes +-(1/2 pi i) sum_m d_{z_m} log Th_{S,l}(z) nu_m(dc) + O(N^{-2}), the C's giving a telescoping sum with slowly varying weight, O(1/N) in total.
   Together with the mirror image (saddles conj c, conj c) the sum over the cut converges to  sum_m d_{z_m} log Th_{S,l}(z) (1/2 pi i) int_{V_1} nu_m,  V_1 = path of c(x) from O_1 to the outer oval along the liquid part of the cut, with its mirror image. The constant is exactly 1/(2 pi i).
   *Mixed terms* (zeta near c, eta near conj c, and conversely; omitted in the first writing): kappa_l(c, conj c) also depends on l. The edge contributes O(1/N) times e^{-2iN Im Phi}, whose phase changes by 2 theta per step, theta = angle of E(al_i,c)/E(al_j,c) in (0,pi) in the liquid region. The sum over the cut is O(1/N) (geometric sums), up to the arctic windows below.
   Near the arctic curves the terms are O(N^{-2/3}) on O(N^{1/3}) edges. In the gas and frozen parts of the cut P_l has no l.
 - int_{V_1} nu_m = 2 pi i (Q^{-1})_{1m} up to orientation (a different path round O_2 changes V_1 by a cycle homologous to 0). -(Q^{-1} grad_z log Th_{S,l}(z))_1 = <k_1>_l+z_1 = d_{l_1} log Th_{S,l}(z)+z_1.
 Hence d_{l_1} log E e^{l.h} = d_{l_1} log Th_{S,l}(z_N) + c_1(l_1) + (real number depending on N) + o(1); the same for l_2; integrate. This is Theorem BB. End of proof.
**All l, and the shift.** Let g_N(l) = log E e^{l.(h-mu_N)}.
 1. For real l' the inverse K_{l'}^{-1} is bounded as in section 5 (columns |w-f_j|<R exact, not small any more) unless the limiting finite-dimensional determinant D_1(l'_1)D_2(l'_2) vanishes; it factorises because the two holes interact only by e^{-const N}. D_j is analytic and D_j(0) != 0, so its real zeros are isolated: there are arbitrarily large L_1, L_2 for which the four corners (+-L_1,+-L_2) are allowed (take different L for + and - if necessary). Th_{S,l'}(z) > 0 for real l'.
  At the corners section 6 gives |grad g_N(l')| <= C. g_N is convex, g_N(0)=0, so g_N(l') <= l'.grad g_N(l') <= C, hence g_N <= C on the rectangle.
 2. |E e^{l.(h-mu_N)}| <= its value at Re l: a normal family on the tube over the rectangle. It converges near l=0 (along sequences with fixed local positions and z_N -> z), so it converges everywhere (Vitali). So Theorem BB holds locally uniformly for all l in C^2, C_j extend to entire functions (for given l_1 choose l_2 and z with Th_{S,l}(z) != 0), and h-mu_N converges in law along such sequences.
 3. E e^{l.h} and Th_{S,l}(z) are periodic under l_j -> l_j+2 pi i. So C_j(l_j+2 pi i) = e^{-2 pi i m_j} C_j(l_j) with m_j = lim mu_{N,j} mod 1. C_j depends on the local position only, so m_j does too. Absorb e^{l_j m_j} in C_j: *the finite-size part is exactly the discrete Gaussian with matrix Q and shift z_N, plus independent integer-valued noises that depend on the local position only.*
  (That the noises are honest probability laws: the C_j are the functions of the one-gas case at the same local position, ../hexproof Theorem M.)

## 7. Second look at the weak points
 1. *Trace constant*: recomputed, see section 6; a mixed term had been forgotten, it is o(1).
 2. *Points where the arctic curve touches a side x_i = -a_i.* Near such a point p_i merges at the level c+(x) (AA, Prop. 3 and "Labels"), so A(x) is the class of a circle round p_i for ALL x in a neighbourhood that includes the side; the other levels (lambda, max over O_j) stay above c+ by a fixed amount, since F_x changes only by a small multiple of log|u-al_i| near p_i. So one element with A = circle round p_i is good on the whole neighbourhood, no interface comes near the point, and compactness holds. A column y in this neighbourhood uses the chart P_{ik} itself (AA, Lemma 2), exact also at the side. The sides x_k = +a_k are dual (B = circle round q_k).
 3. *Columns near an arctic curve*: E_{A(y),B(y)} is an exact column on the ball round y; only upper bounds at distance >= delta_0 enter the error matrix. No uniform asymptotics needed.
 4. *Columns |y| < eps' far from the centre*: the functions int_A beta_b e^{-N int omega}A_w are solutions for fixed A. Moving A across c(y) or conj c(y) gives a term of size e^{N(c(y)-F_x(c(y)))}; since |c(y)-c_0| = O(|y|^2) and |y| <= |x|/M, F_x(c(y)) >= lambda(x)-C|x|^3/M^2. The contour can be on the wrong side of the pair (c_0, c(y)) only if lambda(x) > c+(x), and there the interfaces are chosen on rays with lambda-c+ >= const |x|^3. For M large this is small in the sense of section 4.
 Remaining: a reading by somebody else.
**Evidence.** blind2.out (law at the centres, three shapes, registered); blind3.out (law at NON-central gas points, registered: error .0034, .0010, .0039 at the larger N, threshold .02, alternatives .028-.50); excess.out (size of exact twisted inverses, N = 18, 24, 30); jkernel.out; polres*.out, centre8.out (centre).
**Conditions that have disappeared:** (T), (T'), Lemma K; (J0), (J1); the cusp segment of v1. They came from using one global chart formula for columns in the gas regions and from fixing the residue terms by hand. The numerical statements about them in the repository are correct but no longer needed.
