# The inverse Kasteleyn matrix at the threshold (one gas region about to split)
Candidate proof, read only inside the project. Notation: PROOF.md, ../hexproof/PROOF.md (Theorem H), pinch3.md. l = 0 throughout (no twist).
**Range corrected in POSITIVE.md:** condition (D) is proved there for two equal sides (D >= 1), also with Phi_3 >= -eps N. For three different sides the hypothesis below does NOT reach the threshold unless they are nearly equal in pairs; see POSITIVE.md.
 Phi_m = value of a_m D(0) - (a_j+a_k)|D(2/3)| (times N, i.e. for the half-widths themselves) on the inner oval, as in Theorem Y. Phi_m is the level of the loop through q_m; the one-gas cone is {Phi_1,Phi_2,Phi_3 > 0}.
 The threshold for the neck considered here is Phi_3 = 0; Phi_3 = F(th) if th = q_3 (two equal sides) and F(th) >= Phi_3 always (th = the maximum near q_3).
 I_b(zeta) = beta_b(zeta) S(zeta,eta)/R(zeta), V(x) = (1/2 pi i) int I_b over the vertical loop Re zeta = x, upwards. gamma = a loop in the cell between p_2 = 1/2 and p_1 = 7/6 (it contains q_3 = 5/6). G(u) = R(u+1)/R(u).

**Dressed kernel.** S*(zeta,eta) = S(zeta,eta) - (1/2 pi i) int_gamma S(zeta,u+1) G(u) S*(u,eta) du.
 It exists iff D = det(1+M) != 0, M(u,u') = S(u,u'+1)G(u')du'/(2 pi i). By Fay D = sum_j W_j Th(z+j/2)/Th(z), the normalisation of the law in pinch3.md. P* = the chart formula of Theorem H with S* in place of S.

**Lemma 1 (jump).** S* has the same pole at zeta = eta and the same multipliers under zeta -> zeta+2, zeta+i tau as S. Across gamma+1, I*_left(u+1) - I*_right(u+1) = I*(u).
*Proof.* S(zeta,u+1) ~ 1/(u+1-zeta), so by Plemelj S*_left - S*_right = -G(u) S*(u,eta) at zeta = u+1. Now beta_b(u+1) = -beta_b(u), because the exponents of beta_b add up to -1 and E changes sign under u -> u+1; and G(u)/R(u+1) = 1/R(u). QED

**Lemma 2 (the critical loop cancels).** Rows of K P* - 1 on the rays (i,j) = ties of the two smallest coordinates contain, instead of the difference of two loops of Theorem H step 3:
 ray (1,3): only V*(q_1+2); ray (2,3): only -V*(q_2); ray (1,2): V*(q_2) - V*(q_1), as before. The critical loop V(q_3) = V(gamma) occurs nowhere.
*Proof.* K annihilates beta_b for every fixed zeta, whatever the kernel; so step 1 of Theorem H holds for P*. On the ray (2,3) the row is the sum of the circles round p_3 = 11/6 and p_2+2 = 5/2, i.e. the boundary of the strip 3/2 < Re zeta < 17/6 cut along gamma+1:
 V*(17/6) - V*(3/2) + [V*_left - V*_right](gamma+1) = V*(gamma+2) - V*(q_2) + V*(gamma) = -V*(q_2), since I* changes sign under zeta -> zeta+2.
 On the ray (1,3) the strip is 5/6 < Re zeta < 13/6: V*(q_1+2) - V*(gamma) + V*(gamma) = V*(q_1+2). QED
 With the other sign of G both rays would get the critical loop twice. The cancellation on BOTH rays uses the sign change under zeta -> zeta+2, so it is special to l = 0.
 The position of gamma+1 relative to p_3 does not matter: the difference is a circle round q_3 of beta_b S*/R, which has no pole there inside the hexagon.

**Theorem CC.** Let 0 < tau <= .95 and let the half-widths a = a^{(N)} (N -> infinity) satisfy Phi_1, Phi_2 >= delta N and Phi_3 >= -C log N. Assume D >= d_0 > 0 (condition (D)). Then for every white w at distance <= R from the centre, with the junction of the charts at a suitable distance const N from w,
   K^{-1}(b,w) = P*(b,w) + O(e^{-kappa N}) in the weighted norm of Theorem H, kappa = kappa(delta,tau) > 0.
*Proof.* 1. Charts: as in Theorem Y, item 1 (no two of the sides have to be equal).
 2. Levels. Inequality (*) of Theorem Y, for all m != k and all three rays, is linear in the shape and holds on the closed cone. The shape is within O(log N/N) of it, which changes exponents by O(log N), a power of N.
  On the ray with ties {i,j} the zeta loops that are left have level >= Phi_m + sX with m in {i,j}, m != 3 (Lemma 2). The eta loops have level <= -min(Phi_1,Phi_2,Phi_3) + sX <= C log N + sX. So the gap is >= delta N - O(log N): it stays open although Phi_3 closes.
 3. Size of S*. For Phi_3 >= -C log N one has |G| <= N^{C'} on gamma (choose gamma through th), so all entries of M are <= N^{C'}. S* is a quotient of Fredholm series with denominator D >= d_0. The j-th term of the numerator is a j-fold integral of a Fay determinant, bounded by Hadamard and by the Vandermonde factors by N^{C''}/Gamma(j)^{c}: the numerator is <= N^{C'''}. Same for eta near gamma, after moving gamma inside its cell.
 4. So E^dbl = O(N^C e^{-delta N}). The local part E^loc comes only from the pole at zeta = eta. It is the one of Theorem H, and it is O(e^{-kappa N}) for columns far from the junction (Theorem H, step 4). Neumann series. QED
 **What is assumed or only sketched:** (i) condition (D). For j bounded the Gaussian asymptotics of W_j give W_j > 0 for large N if W_1 > 0, hence D >= 1-o(1); that the tail j -> infinity is negligible is the estimate in 3, whose constants I have not written out. (ii) The column w sits near the neck, where the junction must be moved; the levels on the moved rays follow by continuity only for a small displacement delta' N.

## Checks (dressed_scan.out: 60 digits, exact inverse as reference, white (0,-1,0), t=.23, six positions of the junction)
 Best junction, relative error of the column near the centre; plain = kernel S.
 tau=.3: a=(6,6,4) 1.8e-6, (10,10,7) 2.2e-9, (14,14,10) 1.1e-11, (18,18,13) 2.2e-12, (24,24,18) 7.8e-12, (11,9,7) 4.0e-10, (24,22,17) 7.4e-12; plain 2.3e-3 to .99.
 tau=.4: (6,6,4) 8.6e-6, (10,10,7) 1.1e-6, (14,14,10) 3.1e-8, (20,20,15) 1.3e-10, (24,24,18) 2.4e-12, (24,22,17) 2.4e-12, (28,28,21) 2.3e-12; plain .85 to .95.
 2.4e-12 (tau=.4) is the rounding of the reference itself: hexmp.py (100 digits) differs from it by the same amount. All these shapes have F(th) between -1.9 and -5.2.
 Bad junctions exist: at (24,22,17), tau=.3, one of the six gives 4e-2. Wrong sign of G (dressed.py, small shapes past the threshold): relative error .6 to 2, never small.
 These runs were not registered in advance. The formula has no free constant; the sign of G was tested in both versions before Lemma 2 was written.
**Errors made on the way:** loops touching the small circles; 48 quadrature points for poles of order > 48; the theta series was summed over |k| <= 9 without reducing z, which spoiled the shapes with z > 9. I first blamed the reference inverse for the last one; hexmp.py showed that the reference was right.

## What this does and does not give
 It gives the inverse matrix, hence all local statistics near the neck, uniformly through the threshold (-2F(th) <= C log N), and it explains the tie of pinch2.md as a jump condition.
 It does not yet give the law of (K_1,K_2). A twist l != 0 with its cut starting at the centre breaks Lemma 2 on one of the two rays (the factor -1 becomes -e^l). This is as it should be: the neck is not inside a gas region, and the paths pass on either side of the central face.
 To do: count the paths, i.e. E e^{mu j}, by a determinant on a cut from one gas region to the other, with K^{-1} = P* at l = 0.
