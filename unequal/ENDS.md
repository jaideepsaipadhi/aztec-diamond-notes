# The ends of the critical segment (completes THRESHOLD_PROOF.md, section 2)
Candidate proof, read only inside the project. Marginal shape: F(th) = F'(th) = 0, F''(th) < 0. V_a(x) = value of the critical point near th, a* = the critical point near th+1, L(x) = x.l(th).
By F_{-x}(u+1) = -F_x(u) the end T is the mirror image of -T with maxima and minima, p's and q's, zeta and eta exchanged. So only -T is described.

## 1. Normal form
x = -T+delta, p = delta.l'(th), r = delta.l''(th) (coordinates near -T, because l', l'' are independent), q = F_{-T}'''(th+1), k = F_{-T}''''(th+1).
On the segment p = 0, and r > 0 towards 0: T.l''(th) = -F''(th) > 0. At th the function F_{-T} has a nondegenerate maximum with second derivative A = 2F''(th). With s = u-(th+1):
   F_x = L(x)+ps+rs^2/2+qs^3/6+ks^4/24+...,   V_a(x)-L(x) = p^2/(2|A|)+O(|delta|^3).
**Lemma 19.** Let c(x) be the level of the interior saddle for liquid x near -T.
 *Generic case q != 0.* The boundary of G is p = r^2/(2q)+..., tangent to the segment; liquid: pq > r^2/2. There c(x)-L(x) = -pr/q+r^3/(3q^2)+kp^2/(6q^2)+higher order. So:
  (i) V_a = c on one curve from -T into the liquid, r = -q(1/(2|A|)-k/(6q^2))p+...; V_a > c on its side towards 0 ("free"), V_a < c beyond it ("forced").
  (ii) On the line r = w_0 > 0, V_a-c >= (w_0^3/(6q^2))(1-o(1)) at all liquid points near -T, with the minimum at the boundary of G.
  (iii) On the prolongation of the segment beyond -T (r < 0; it stays in G) th+1 is a maximum of level L, and the minimum next to it has the level L-(2/3)|r|^3/q^2.
 *Cusp q = 0.* This is the case of two equal sides (reflection symmetry). Then k < 0, -T is a cusp of the boundary of G (max-min-max), and the segment enters it along its axis.
  (i') Beyond the tip, c-L = 3r^2/(2|k|) > V_a-L = 0 on the axis: forced; the forced set is bounded by two curves p ~ +-const |r|^{3/2} from -T.
  (ii') On r = w_0 > 0, V_a-c >= (w_0^2/(2|k|))(1-o(1)) at all liquid points near -T.
*Proof.* Generic: the critical points are s = (-r+-i(2pq-r^2)^{1/2})/q; in the variable s+r/q the cubic is odd up to the constant -pr/q+r^3/(3q^2), and the critical values of the odd part are imaginary. The quartic term gives k s^4/24 with s^2 = -2p/q. This is the expansion; at the boundary p = r^2/(2q) it equals -r^3/(6q^2).
  On r = w_0 the derivative of c-L in p is Re s = -w_0/q (envelope), so c-L decreases when p q grows: (ii). (i) follows by comparing with p^2/(2|A|); (iii): the second critical point is s = -2r/q.
  Cusp: k > 0 is impossible, because then crossing r = 0 would add two critical points to the six. On the axis s^2 = 6r/|k|, value 3r^2/(2|k|). On r = w_0 the boundary of G is at s^2 = 2w_0/|k|, value -w_0^2/(2|k|). For larger |p| the derivative of c-L in p is Re s = -(1/2)(real root), of sign opposite to p. QED
 *Check* (ends_run.out; 3 generic shapes, 2 cusps): A/F'' = 2.000000; all leading terms with ratio tending to 1 (within 2% at the smallest scale; the curve in (i) within 4%); the minimum in (ii), (ii') is 1.05-1.14 times the stated value at finite w_0 and is taken at the boundary of G.
 The first version of this check had one error of mine: the quartic term in (i) was missing, and no sign change was found where I expected it.

## 2. The elements near -T
 In the liquid region take for A(x) always the steepest ascent arcs of c(x). They are continuous in x except on Stokes curves, where the arc runs into another critical point of O; that point has a level M > c(x), and the element changes by the loop through it.
 **Forced set.** Where V_a <= c no loop through a can occur in this way: the element is unique. In the ball |x+T| <= r_0 use one element for the whole liquid part, the one of the forced set. If a Stokes curve with the loop through a ends at -T, it is moved to |x+T| = w_0; there the jump has the margin of Lemma 19 (ii), (ii') (it is only needed on the free side).
 **Inside G.** Beyond Gamma the element is 0. In the generic case the prolongation of the segment stays in G; there the wave has the level L and phi lies strictly between L-(2/3)|r|^3/q^2 and L: a margin again.
 **Gamma.** It crosses the segment at r = w_0. On the liquid side it has the margin (ii), (ii'); on the other side it runs into G, where the wave is dropped at the wall of the tube with the margin kappa(rho). In the cusp case both sides of Gamma are of the first kind.
  So the critical wave is dropped without margin exactly at the crossing of Gamma and the segment. This is the term UV.
 **The end T.** The saddle c(x) of the liquid region runs into a at T. So the arc A(x) becomes the loop through a, which is the critical wave: it enters the tube by continuation, no jump is made. The statements dual to the above concern B(y) and the columns.

## 3. Columns y near -T
 All y with |y+T| <= 2w_0 (liquid, or in the collar) are treated as y on the arctic curve in BB 4: the element E_{A(y),B(y)} is used without jump on the ball |x+T| < r_0. Outside this ball the jumps for y = -T have a margin g(r_0) > 0: two points x, y on the segment have the critical point th+1 in common, but backwards (towards 0) the kernel J_V has a linear loss, and forwards the margin is that of (iii) or (i').
 The exponents depend on y continuously, uniformly in x. So the margins persist for |y+T| <= 2w_0 if w_0 is small compared with g(r_0). First r_0 is chosen, then w_0. This settles item 3 of THRESHOLD_PROOF.md, section 2.
 For the whites on Gamma the contour B(y) contains the loop through a* near th+1 as its lowest part, F_y''(th+1) = w_0 (1+o(1)) > 0 in the generic and in the cusp case; so the eta integral is the one used in section 3 there (nondegenerate for fixed w_0).
