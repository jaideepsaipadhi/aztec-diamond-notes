# Law of the two gas heights at the threshold
**Literature:** the two transitions from one to two gas regions are described, and announced as future work, in van Horssen-Kuijlaars, arXiv:2611.24278, section 3.5. See LITERATURE.md.
Candidate proof. Step 4 is written out in STEP4.md for two equal sides; constants are not explicit. Read only inside the project. Notation: DRESSED.md, pinch3.md, ../hexproof/PROOF.md.
**Range corrected in POSITIVE.md:** condition (D) is proved there for two equal sides (D >= 1), also with Phi_3 >= -eps N. For three different sides the hypothesis below does NOT reach the threshold unless they are nearly equal in pairs; see POSITIVE.md.

**Theorem DD.** Let 0 < tau <= .95, Phi_1, Phi_2 >= delta N, Phi_3 >= -C log N, and let f_1, f_2 be faces near +-(d N, -d N, 0), d > 0 small and fixed. Let h_i be the height at f_i. Up to integers and orientation
   (h_1,h_2) = (K_1+Y_1, K_2+Y_2) + o(1) in law, with Y_1, Y_2 independent local gas fields, independent of (K_1,K_2), and
   P(K_1 = m, K_2 = m+j) = W_j e^{-s(m+j/2+z)^2} / sum,  j >= 0,  s = 2 pi/tau,  z = t - l_2/2.
 W_j = the contour integral of pinch3.md. In terms of generating functions, with M_L(u,u') = S_L(u,u'+1) G(u') du'/(2 pi i) on gamma and D_L(x) = det(1 + x M_L):
   E e^{L K_1 + mu (K_2-K_1)} = Th_L(z) D_L(e^mu) / (Th_0(z) D_0(1)).
 (Fay: D_L(x) = sum_j x^j W_j Th_L(z+j/2)/Th_L(z).)

## 1. Twisted inverse with the twist at f_1
 K_L = K with weight e^{L} on a cut from f_1 to the boundary, away from f_2. P*_L = chart formula with junction f_1 and kernel S*_L, dressed with lam G.
 **Lemma 3.** (a) Junction f_1: the critical loop cancels on the ray that passes the neck iff lam = 1. Junction f_2: iff lam = e^{L}. (b) On the two other rays all rows are exponentially small.
 *Proof.* (a) Lemma 2 of DRESSED.md with multiplier -e^{L} instead of -1 for zeta -> zeta+2. The ray through the neck is (1,3) or (2,3). Its strip contains gamma+1 and ends at gamma or at gamma+2: the row contains (lam-1)V(gamma) or (lam-e^{L})V(gamma).
  (b) Ray (1,2) never contains V(gamma). The third ray starts at f_1 and goes away from the neck. Its rows contain const * V(gamma), but at x on this ray (x_1-x_2) has a fixed sign and |x_1-x_2| >= c d.
  F_x(u) = F(u)+N x.l(u), and at th (on the inner oval) d/du of x.l is proportional to (x_1-x_2) for two equal sides, and not 0 for d small otherwise, while F'(th) = 0, |F''| = O(N). So the loop V(th+rho), rho of the right sign, has level larger by N(c d rho - C rho^2) >= c' N for rho small.
  The zeta loop may be moved: S*_L has no singularity for zeta near gamma as long as eta is not there. In the weight of Theorem Y the row is <= N^{C'} e^{-c' N}. QED
 With Lemma 3 the Neumann series of Theorem H (steps 4, 5; for all L Theorem L) applies. Condition (D) now reads D_L(1) != 0; for real L it follows from W_j > 0.
 **At the neck itself** (junction 0) both rays are critical and ask for lam = 1 and lam = e^{L}: no choice works for L != 0. The height there is not a gas height.

## 2. Two identities
 **Lemma 4.** d/dL S_L(x,y) = (1/2 pi i) int S_L(x,ze) S_L(ze,y) dze for the vertical loop in the cell beyond x and y (outside); for the loop between x and y the right side gets the extra term -+S_L(x,y).
 *Proof.* The right side as a function of y has the multiplier of S_L, and its pole at y = x cancels the change of the multiplier; both sides are d/dL of the same section. The difference is holomorphic with a generic multiplier, hence 0; moving the loop across a pole gives +-S_L. (trace_id.out: 6 digits, 3 cases, both loops.) QED
 **Lemma 5.** Let reg(u) be the constant term of S*_L(u,y) at y = u. Then - (1/2 pi i) int reg(u) du - z = d/dL log( Th_L(z) D_L(1) ) for lam = 1 and the loop in the cell after gamma+1, and the same with D_L(e^{L}) for lam = e^{L} and the loop in the cell before gamma+1.
 *Proof.* The first part of reg is (1/2) d_v log Th_L(z), as in Theorem H, steps 6-7. The rest is -tr[(1+lam M_L)^{-1} lam G int S_L(u,ze)S_L(ze,u'+1) dze]; by Lemma 4 this is -tr[(1+lam M_L)^{-1} d_L(lam M_L)] = -d_L log det(1+lam M_L). QED
 Check (trace_id.out, a = (12,12,9), (12,10,8), L = .7): equality to 8 digits in the four matched cases; in the four crossed cases (wrong loop for lam) it fails by .24-.39.

## 3. Law of K_1 (and of K_2)
 d/dL log det K_L = sum over the cut from f_1 outwards of K_L K_L^{-1}. As in Theorem H, step 6, Fay's identity telescopes the sum; the boundary term vanishes; the double pole gives reg on one loop. Along this cut |x_1-x_2| >= c d, so the critical parts of the double integral are removed by the same shift as in Lemma 3 (b). Here H has a pole at eta = zeta mod 1, and the shift must not cross it, or a term tr X = E j would appear. It does not: on the cut from (d,-d,0) outwards the charts are (2,1), the loops are zeta near 1/2+0 and eta+1 near 7/6-0, and the gain (l_1-l_2 decreases there) asks for eta+1 to the right of zeta, as it is. Mirror image at f_2. (referee_thr.out: this part falls to 4e-6 with d, while the part between f_1 and f_2 tends to tr X.) With Lemma 5:
   E e^{L K_1} = Th_L(z) D_L(1)/(Th_0(z) D_0(1)),  E e^{L K_2} = Th_L(z) D_L(e^{L})/(Th_0(z) D_0(1)),
 times the local factor C(L) of Theorem H. The two formulas are the case mu = 0 and mu = L of the theorem: consistent.

## 4. The joint law (sketch; full version for two equal sides: STEP4.md)
 E e^{L h_1 + mu(h_2-h_1)} / E e^{L h_1} = det(1 + (K_{L,mu}-K_L) K_L^{-1}), a determinant on the cut from f_1 to f_2 through the neck. Insert K_L^{-1} = P*_L = (single integral) + (double integral).
 (i) The single integrals alone give the gas expectation of e^{mu(Y_2-Y_1)}, which factorises up to e^{-cN}.
 (ii) The critical part of the double integral is int int f_eta S*_L(zeta,eta) g_zeta near zeta = u, eta = u'+1. Dress it with the inverse of (i). In the gas the twist on the segment is a gauge change away from f_1, f_2: by telescoping, beta_zeta is multiplied by e^{mu} on one side of the segment and by 1 on the other, plus terms at the two ends.
  So the pairing of g_zeta and f_eta over the segment is (e^{mu}-1) * delta(eta-zeta-1) + end terms. The end terms have the factor e^{N f_i.(l(eta)-l(zeta))} and a simple pole at eta = zeta+1; moving zeta and eta by +-rho gains e^{-c d rho N}, against e^{C rho^2 N}: exponentially small.
 (iii) Therefore the ratio is det(1 + (e^{mu}-1) M_L (1+M_L)^{-1}) = D_L(e^{mu})/D_L(1), times the factor of (i). With step 3 this is the theorem.
 To be written out: norms in (ii), and the uniform estimates for the tail in j.

## Numerical evidence
 * The law: pinch4.out, registered in advance, 6 shapes, exact determinants, errors 1.7e-6 to 1.8e-4.
 * Lemma 3 (twist3.py, L = .7, exact twisted columns, 60 digits). a = (18,18,13), tau = .3, twist at +-(14,-14,0): lam = 1 gives 1e-4 on one side, lam = e^{L} gives 6e-6 on the other; every other factor (0, e^{-L}, or the two exchanged) gives >= 4e-2. The error falls with the distance of the twist from the neck (8, 11, 14 steps): 2e-2, 3e-3, 1e-4 and 3e-3, 2e-4, 6e-6.
  This is the first approximation without the Neumann correction; it is not as small as for L = 0 (1e-11).
 * twist_scan.out: 7 shapes, 5 positions of the twist on each side. The predicted factor reaches 2e-4 to 1e-2 on one side and 3e-6 to 3e-3 on the other. **It does not separate the factors everywhere:** in some shapes the wrong factor is as good at some positions ((10,10,7), (18,18,13) and (24,24,17) in this scan), with twists that are off the axis or in a direction where the straight rays leave the region of good levels. a = (24,24,17) fails for twists far out on the axis already at L = 0 (1e-2), while other junctions give 8e-12.
 * None of the runs for Lemma 3 were registered in advance. The pattern (1 on one side, e^{+-L} on the other, nothing at the neck) was stated before the first run.
