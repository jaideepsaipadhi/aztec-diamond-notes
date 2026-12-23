# Theorem GG: the threshold for all shapes
**Literature:** the two transitions from one to two gas regions are described, and announced as future work, in van Horssen-Kuijlaars, arXiv:2611.24278, section 3.5. See LITERATURE.md.
**Exception:** "all shapes" means all marginal shapes with (S0). This excludes the shapes whose two smaller half-widths are equal, where the critical point th is degenerate at the threshold; see RH_MATCHING.md, section 4.
Candidate proof, read only inside the project. It rests on ONEGAS_PROOF.md (Theorem FF, A1, A2, part B), THRESHOLD_ALL.md (Lemmas 17, 18), THRESHOLD.md (Lemmas 4, 5) and STEP4.md (Lemmas 10, 11). For two equal sides it gives a second proof of Theorems CC, DD in the window, and removes the restriction to gas points near the neck.

**Setting.** a^{(N)} -> a, a marginal ((S0): the lowest of the three maxima of F on O is 0, at th, nondegenerate; the other two positive). F(th) >= -C log N for the actual half-widths. Any three sides, any tau > 0. G = gas region of the marginal shape. By Lemma 17 the weight inequality is strict except on the segment [T,-T], F'(th) = 0 = T.l'(th).
 The segment touches the boundary of G at T and -T and divides G into two parts G_1, G_2. (In general the segment is tangent to the boundary at T and -T; for two equal sides these points are cusps. The first version said "tangency" in all cases; see ENDS.md.)
**Theorem GG.** (a) K^{-1} = [P0 - P0 U(1+M)^{-1}V] + O(e^{-kappa N}) in the weight phi, with P0, U, V below. The bracket is the one-gas formula with S replaced by the dressed kernel S*.
 (b) Let f_1, f_2 be faces near N x_1, N x_2 with fixed x_i in G_i. Up to integers and orientation (h(f_1),h(f_2)) = (K_1+Y_1,K_2+Y_2) with Y_1, Y_2 independent local gas fields, independent of (K_1,K_2), and P(K_1=m,K_2=m+j) ~ W_j exp(-(2 pi/tau)(m+j/2+z)^2), up to an exponentially small error. z = -t+(1/2)sum(p_k-q_k)N a_k, W_j on the loop gamma of Lemma 18.

## 1. The weight and the critical wave
 phi as in A2, but strict only outside a tube of width rho around [T,-T]: phi(x')-phi(x) <= (1-kappa(rho)) d-length for paths outside the tube, and <= d-length + C|a^{(N)}-a| inside. (Same proof; compactness is applied to paths that leave the tube, Lemma 17. On the segment phi is forced to be linear with slope l(th).)
 **Critical waves:** for u in gamma, W_u(b) = beta_b(u)/R(u). K W_u = 0 on the whole lattice. In the weight, W_u is bounded by e^{-F(th)} <= N^C on the tube and exponentially small outside it, after integration against functions that are analytic near th. *They need no continuation:* they are exact solutions everywhere. This is why a tube is harmless.
 In the partition of ONEGAS_PROOF.md (BB 4) the critical wave is the difference of two elements that differ by the loop through th (level V_a). In the liquid region near one end, say T, one of them is forced, near the other end the other one. So the separating curve must cross the segment, and by Lemma 17 it does so without margin; everywhere else there is a margin.

## 2. The approximate inverse P0
 Fix w_0 small. Gamma = a curve that crosses the segment once, transversally, at distance w_0 from the end -T; beyond the tube it is any separating curve with margin. "Before" = the side of T.
 1. *Columns y in the liquid region, near the arctic curve, frozen, or in the collar of width w_1 > 2 w_0 of the boundary of G:* good elements as in BB 4. Inside G they are set to 0 outside the tube; in the tube, before Gamma, the critical wave is kept; at Gamma it is dropped.
 2. *Columns y in G, before Gamma, outside the collar:* P0 = J_V. The cutoff is lateral (outside the tube, where the loss is >= kappa(rho)) and backwards (there the loss is linear in the distance, because d(-e) + l(th).e > 0). Forwards in the tube J_V is kept up to Gamma and dropped there. If y is not in the tube, the cutoff circle of BB 5 is used until it meets the tube.
 3. *Columns after Gamma* lie in the collar if they are in the tube: type 1.
 The elements near T and -T, the position of Gamma there and all margins are written out in ENDS.md.
 For the twisted matrix K_L (cut from f_1 to a side, not meeting the segment) the elements are multiplied by the transport factors, as in BB 3; columns near f_1 as in BB 5.
 **Errors.** K P0 = 1+E. All jumps outside the tube have a margin: e^{-kappa N}. In the tube the elements and J_V are exact solutions; the only jump is at Gamma, where a combination of waves W_u is dropped. So
   E = E_s+U V,  ||E_s|| <= N^{C}e^{-kappa N},  U(w',u) = (K 1_{before} W_u)(w') for w' on Gamma,
   V(u,w) = (1/2 pi i) int S_L(u,eta)R(eta)omega_w(eta) d eta over B(y) for columns of type 1,  V(u,w) = R(u)omega_w(u) for columns of type 2.
 (For type 2: J_V = (1/2 pi i) int_gamma beta_b(u) omega_w(u) du.) U, V are bounded by powers of N in the weight.

## 3. The operator VU
 The rows of UV lie on Gamma. The whites on Gamma are columns of type 1 (Gamma is in the collar): their eta contour contains the critical loop gamma+1, the rest is exponentially smaller. So
   (VU)(u,u'') = int_gamma S_L(u,u'+1) R(u'+1) [sum over Gamma of omega_{w'}(u') (K 1_{before}W_{u''})(w')] du'/(2 pi i) + small.
 The sum telescopes to H at the two ends of Gamma, times 1/R(u''). The ends are off the segment, on opposite sides of the line {x.l'(th) = 0}, so the shift argument of Lemma 11 (b) applies: the sum is the delta function at u' = u'' up to e^{-kappa N}. Therefore VU = M_L + O(e^{-kappa N}), M_L(u,u') = S_L(u,u'+1)G(u')du'/(2 pi i).
  (With the factor e^{L} if the cut of K_L is on the other side: junction f_2 instead of f_1. This is Lemma 3 of THRESHOLD.md.)
 The shift works for Gamma at any point x of the segment: there F_x'(th) = 0 still holds, and the loss is quadratic with F_x''(th), F_x''(th+1), which are finite, while the gain is linear in the lateral distance.
 *Check* (shifted_line.out; 5 shapes, 4 of them with three different sides; lines through the points -.8, -.4, 0, .4, .8 of the segment; F(th) from -2.9 to -5.3): tr(X Q0)/tr X - 1, X = M(1+M)^{-1}, is 1e-4 to 1.7e-1 for lateral distance 6, 4e-12 to 5e-3 for 12, 6e-13 to 1.4e-5 for 18. It is smallest near the ends of the segment, where Gamma is placed. The determinant identity of Lemma 11 holds with 5e-12 to 6e-3 at distance 12.

## 4. Conclusion
 By Lemma 18 det(1+M_L) >= 1-o(1) and ||(1+M_L)^{-1}|| <= N^{C'}. So 1+UV is invertible, (1+UV)^{-1} = 1-U(1+VU)^{-1}V, with norm <= N^{C''}; E_s is a small perturbation. This gives (a). Inserting U and V: P0 U is the critical wave before Gamma, and S - S mu (1+M)^{-1} S = S*.
 (b): Law of h(f_1): d/dL log det K_L on the cut from f_1 to a side. The cut stays away from the segment, so the critical part of the double integral is exponentially small on it (shift), except for the residue at the double pole, which is the constant term of S*_L: Lemma 5 gives d_L log(Th_L(z)D_L(1)). Exact telescoping as in ONEGAS_PROOF.md, BB 6.
  Joint law: Lemmas 10, 11 for a lattice path from f_1 to f_2 that crosses the segment once. On it K_L^{-1} = g + (critical double integral with S*_L) + O(e^{-kappa N}), because the weight is strict away from the segment. det = (gas factor) * D_L(e^mu)/D_L(1). The end terms are small because f_1, f_2 are at fixed distances from the segment, on both sides. QED

## 5. Points a referee should look at first
 1. ENDS.md: the elements near the two ends T, -T (tangency or cusp), where the curve {lowest maximum on O = c(x)} of the liquid region reaches the boundary of G.
 2. Section 2, item 2: J_V for columns in the tube is cut laterally; the margin kappa(rho) comes from a compactness argument.
 3. a^{(N)} differs from a by O(log N/N), which changes exponents by O(log N). For larger deviations (F(th) = -eps N) only the case of two equal sides is covered (POSITIVE.md, STEP4.md), near the neck.
 4. Everything in ONEGAS_PROOF.md, C.

## 6. Tests of the statement
 pinch4.out (registered 8a22da9; six shapes, all with three different sides; gas points at the gas centres, which are far from the neck: errors 1.7e-6 to 1.8e-4); dressed_scan.out; ff_test.out before the threshold.
