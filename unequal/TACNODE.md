# The exceptional shapes: two equal smaller half-widths, a = (b,b,a_3), b < a_3
(Sides: one short side between... two equal long ones; RH_MATCHING.md, section 4.) Registered before the test in section 3.
**Geometry.** F(2/3-u) = -F(u) on the double cover, so m = 1/3 is a zero of F. F(m+s) = f_0+f_1 s+f_3 s^3/6+..., f_0 = 0 by symmetry, f_3 > 0 of order N. Before the threshold f_1 < 0: a maximum and a minimum near m, of opposite values, and the same near m+1. At the threshold f_1 = 0, all merge. So the point x = 0 lies on two arcs of the boundary of the gas region at once: the gas region is pinched at one point and the two liquid regions beside it touch (a tacnode).
**Two loops.** gamma_1 on Re u = 1/3-sigma, gamma_2 on Re u = 4/3+sigma: two critical paths, of opposite orientation. Weights W_{j1 j2} = coefficients of det(1+M diag(x_1,x_2)) on L^2(gamma_1)+L^2(gamma_2), M(u,u') = S(u,u'+1)G(u')dv'/2 pi, divided by Th(z+(j1+j2)/2)/Th(z).
 **Law (conjecture):** P(K_1=m,K_2=m+j) ~ sum_{j1-j2=j} W_{j1 j2} exp(-(2 pi/tau)(m+j/2+z)^2), plus independent gas noise, for the heights at the two gas centres +-(k,k,-2k).

## 1. The scaling limit
 xi = -2f_1/f_3^{1/3},  h = f_3^{-1/3}/|Eh(0,1)| (of order N^{-1/3}).
 **sum_n W_{n,n} -> F_2(xi),   sum_n W_{n+1,n} ~ h e^{-2f_0} q(xi)F_2(xi),   sum_n W_{n,n+1} ~ h e^{2f_0} q(xi)F_2(xi)**,
 F_2 = Tracy-Widom distribution function (unitary ensemble), q = Hastings-McLeod solution of Painleve II.
 *Derivation.* W_{10} = (1/2 pi e_1) int e^{-2F(m+iv)}dv = h e^{-2f_0} Ai(xi). For u in gamma_1, u' in gamma_2 the kernel has the small denominator u-u'-1 (mod 2); M_{12}M_{21} is, after s = f_3^{-1/3}w, minus the Airy kernel on L^2(xi,infinity). So the balanced part is det(1-K_Ai) = F_2. The entries M_{11}, M_{22} are smaller by h; to first order they give F_2 <delta_xi,(1-K_Ai)^{-1}Ai> = F_2 q.
 *Check* (tacnode.out; tau = .3, .4, .6; N = 100, 400, 1600): ratios computed/predicted tend to 1 like N^{-2/3} for xi = 2, 0, -1.5 (within 4e-3 at N = 1600, also with f_0 = .25-.55), e.g. xi = 0, tau = .4: 1.0033, 1.0013, 1.0005. For xi <= -3 the sum over n cancels and double precision fails in part of the runs (visible as wild numbers); there only tau = .6, xi = -3 is conclusive (.982, .995, .998).
**Consequence.** In the window |xi| = O(1), f_0 = O(1) the relative weight of j = +-1 is h q(xi)e^{-+2f_0} = O(N^{-1/3}). So *the one-gas law survives this threshold*, with an error N^{-1/3} instead of an exponentially small one. For xi -> -infinity, q ~ (-xi/2)^{1/2}: the weight of j = +-1 becomes of order one only at a macroscopic distance beyond the threshold. At the other shapes the threshold is passed in a window of width log N/N.

## 2. Exploratory comparison with exact determinants (special_explore.out)
 (11,11,19), (15,15,26), (22,22,38) at tau=.4 and (8,8,15), (17,17,32) at tau=.3: two-loop law: total variation up to 1.9e-2, 2.1e-2, 4.6e-3, 4.0e-2, 2.0e-2; one-gas law: 2.0e-1, 8.5e-2, 7.5e-2, 1.9e-1, 6.4e-2. The gas regions are small; e^{-gap} = .43, .17, .10, .74, .29.
 A first run gave nonsense for the larger shapes (.94): matrix entries up to 1e25 in an unbalanced gauge. Corrected by a diagonal similarity.

## 3. Registered test
 tau=.4: (26,26,45) k=21, (22,22,40) k=19, (22,22,36) k=16; tau=.3: (25,25,47) k=22, (34,34,64) k=31; tau=.6: (23,23,33), (30,30,43) with k from special_run.centre. t = .05, .3, .6.
 PASS: in every shape the largest total variation over t is (i) < .3 e^{-gap} and (ii) at most half that of the one-gas law.

**Result (special_test.out): PASS in all 7 shapes, (i) and (ii).** Largest total variation over t, two-loop law / allowed / one-gas law:
 (26,26,45): 2.0e-3 / 1.6e-2 / .16;  (22,22,40): 2.7e-2 / .105 / .15;  (22,22,36): 9.5e-4 / 5.0e-3 / 1.6e-2;  (23,23,33): 6.1e-3 / 4.5e-2 / .17;  (25,25,47): 4.4e-3 / 4.5e-2 / .16;  (34,34,64): 2.9e-3 / 1.2e-2 / 5.9e-2;  (30,30,43): 2.7e-3 / 2.3e-2 / .15.
 The two-loop law is better by factors 5.5 to 80. The two orientations agree because W_{10} = W_{01} by symmetry; an unsymmetric shape would be needed to test them.
 *Remark.* The one-gas law is the limit in the window, but its error at these sizes is large (up to .17): h q is multiplied by Th(z+1/2)/Th(z), up to e^{pi/(2 tau)}, when z is near an integer.

## 4. Status
 * Section 1: derivation; the convergence M_{12}M_{21} -> -K_Ai in trace norm is standard steepest descent and not written out.
 * The two-loop law: conjecture with a passed registered test. The proof should follow THRESHOLD_PROOF.md with two critical waves; the critical segment is degenerate there (T = -T = 0), so the construction of P0 has to be changed: the liquid regions touch.
 * (Update: the limit functions are known for winding numbers of Brownian motions with drift, Buckingham-Liechty; they fit our weights numerically, ktacnode2.out. No proof in our model. See LITERATURE.md, section 2.)
 * f_0 != 0 (two smaller half-widths nearly equal): e^{-2f_0} of order N^{1/3} makes j = +-1 likely; this interpolates to the generic threshold. Then the weights with |j| >= 2 involve further Painleve II tau functions. Not worked out.
 * Literature: LITERATURE.md. The limit functions are those of Liechty-Wang for winding numbers; the transition itself is announced as future work by van Horssen-Kuijlaars (arXiv:2611.24278, section 3.5).
