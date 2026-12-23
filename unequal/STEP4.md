# Counting the paths through the neck: step 4 of THRESHOLD.md written out
Candidate proof, read only inside the project. Two equal sides a_1 = a_2 (so th = q_3, Theorem EE), 0 < tau <= .95, Phi_1 = Phi_2 >= delta N, Phi_3 = F(th) >= -eps N, L and mu real. First delta is given, then d small, then eps small.
 f_1 = (dN,-dN,0), f_2 = (-dN,dN,0) (as in THRESHOLD.md; the first version of this file had them exchanged). At the junction f_1 the jump factor is 1. T = the 2dN edges (w,b), w = (m,-m-1,0), b = (m+1,-m,0), between them. K_L has its cut from f_1 outwards, away from T.
 B(w,b) = (e^{mu}-1)K(w,b) on T. X = M_L(1+M_L)^{-1} on L^2(gamma). beta_b(u), omega_w(u): the kernel functions; K beta = 0, omega K = 0.

**Lemma 9 (the inverse on T).** For whites and blacks on T: K_L^{-1}(b,w) = g(b,w) + A(b,w) + O(e^{-kappa N}) in the gauge weight, with g the gas inverse (twisted near f_1 by L) and
   A(b,w) = -+ int int_{gamma x gamma} beta_b(u) R(u)^{-1} S*_L(u,u'+1) R(u'+1) omega_w(u') du du'/(2 pi i)^2.
*Proof.* Seen from the junction f_1, T is a straight cut: all its blacks lie in zeta chart 1 and all whites in eta chart 2 (smallest coordinate 1, largest 2). By Lemma 3 and the Neumann series K_L^{-1} = P*_L + O(e^{-kappa N}). The zeta circle round p_1 is V(q_2)-V(q_3), the eta circle round q_2 is V(p_3)-V(p_1), and V(q_3) = gamma, V(p_3) = gamma+1.
 The product gamma x (gamma+1) is A (omega_w(u'+1) = -omega_w(u')). In each of the other three products one loop is not critical. At x = 0 the exponent is <= -delta N + O(eps N); on T it changes by at most CdN. So these products are e^{-(delta-Cd-C eps)N}, except for the residue at zeta = eta where the two loops V(q_2), V(p_1) pass each other. This residue completes the single integral to g. QED

**Lemma 10 (reduction to the loop).** Let Delta = det(1+Bg). For real mu it has a positive limit, C(L-mu)C(mu)/C(L) with the local factors C of Theorem L, up to e^{c mu}. Then
   E e^{L h_1+mu(h_2-h_1)}/E e^{L h_1} = Delta * det(1+XQ) (1+O(e^{-kappa N})),  Q(u',u) = +- (1/2 pi i) (R(u')/R(u)) sum_T omega_w(u') (B psi_u)(w),  psi_u = (1+gB)^{-1} beta(u).
*Proof.* det(1+B(g+A)) = det(1+Bg) det(1+(1+Bg)^{-1}BA) and (1+Bg)^{-1}B = B(1+gB)^{-1}. A factorises through L^2(gamma) with the middle factor S*_L G du' = X. Cyclicity of the determinant.
 The limit of Delta: it is the gas expectation of e^{mu(Y_2-Y_1)} (tilted by L at f_1). It factorises because the gas correlations decay and the two ends are at distance 2dN. For real mu it is an expectation of a positive variable. QED

**Lemma 11 (the pairing is a delta function).** det(1+XQ) = det(1+(e^{mu}-1)X)(1+O(e^{-kappa N})).
*Proof.* (a) Telescoping: omega_w(u') K(w,b) beta_b(u) = H_{f}(u',u)-H_{f'}(u',u), f, f' the two faces of the edge (Fay). So sum_T omega K beta = H_{f_2}-H_{f_1}. Each H_f has a simple pole at u' = u with the same residue; the difference is regular.
 (b) Shift. |H_f(u',u)| <= C e^{f.(l(u')-l(u))}/|u'-u|. As f.l' at th is proportional to f_1-f_2, it is of size dN with opposite signs at f_1 and f_2. In X(a,u')R(u')[H_{f_2}-H_{f_1}](u',u)R(u)^{-1}X(u,.) all functions are analytic in a strip round gamma. Shift u' by +rho and u by -rho in the term with f_2, and the other way round in the term with f_1.
  In one of the two terms the shift crosses the pole u' = u. The residue is the identity on L^2(gamma) (sign fixed by orientation). What remains has the factor e^{-(2c d rho - C rho^2)N} |X|. Away from the inner oval, |v-tau/2| >= v_0, the derivative of f.l may have the other sign, but there F exceeds F(th) by c v_0^2 N, which beats C d rho N for d small.
  |X| <= C e^{2 eps N} on the strip (Theorem EE: the resolvent has norm <= 1). With rho = c'd and eps << d^2 the rest is O(e^{-kappa N}).
 (c) psi. Let chi be the indicator of the half strip on one side of T, bounded by T and by two rays from f_1 and f_2 perpendicular to T, up to the boundary of the weight region (length O(N)). psi' = e^{-mu chi} beta satisfies K_mu psi' = r, where K_mu = K+B and r is supported on the two rays. So psi_u = psi' - (1+gB)^{-1} g r.
  On the rays |x_1-x_2| >= dN: as in Lemma 3 (b), shifting u by +-rho gives r a factor e^{-(c d rho - C rho^2)N} in the weight e^{phi}. In this weight g is polynomially bounded. On T itself the weight is constant (l_1 = l_2 at th) and g(b,w) decays exponentially in the distance: its loop Re u = 1/3 can be moved to either side. So 1+gB is an exponentially localised matrix on a segment. In the middle its inverse is g with the gauge factor e^{-mu chi}; at each end it is a localised perturbation of this, invertible because Delta has a positive limit. Hence (1+gB)^{-1} is bounded and localised, uniformly in the length of T (referee_thr.out: norm 1.0 and 4.5 for mu = +-1.5, the same for d = 4, 8, 16, 32 and tau = .3 ... .9). The sums have O(N^2) terms. So the r-terms contribute O(N^C e^{-kappa N}) to Q.
 (d) On T, psi' = beta if chi is put on the other side of T from the blacks. Then Q = (e^{mu}-1)*(identity) + O(e^{-kappa N}) by (a), (b). (With chi on the side of the blacks one gets -(1-e^{-mu}) with the opposite residue: the same statement with the orientation of the paths reversed.) QED

**Theorem DD, conclusion.** det(1+(e^{mu}-1)X) = det(1+e^{mu}M_L)/det(1+M_L) = D_L(e^{mu})/D_L(1). With step 3 (E e^{L K_1} = Th_L(z)D_L(1)/(Th_0(z)D_0(1)) times C(L)):
   E e^{L h_1+mu(h_2-h_1)} = C(L-mu) C(mu) Th_L(z) D_L(e^{mu})/(Th_0(z) D_0(1)) + exponentially small, up to integers.
 The left factors are the generating functions of Y_1, Y_2; the rest is that of (K_1, K_2). Both sides are Laplace transforms on an open set of real (L,mu), with uniformly bounded exponential moments: this gives the convergence of the joint law. So Theorem DD is a candidate theorem for two equal sides, with exponentially small errors, for Phi_3 >= -eps N.

## Checks
 step4.py (step4.out), step4b.py, step4c.py (step4b.out): det(1+XQ) computed from the definition, with (1+gB)^{-1} by linear algebra, against D_L(e^{mu})/D_L(1).
 * a = (14,14,10), tau = .3, d = 3, 6, 9, 12 steps, mu = .8: relative error 7e-2, 3.1e-2, 3.8e-3, 1.8e-4. The signs of g and Q were found from this run and then kept fixed.
 * Signs fixed, d = .6 a_1, 15 shapes up to (44,44,33), mu = +-1, +-.5: largest error 1.0e-2 at the small sizes, 1.4e-5 to 4.4e-4 for a_1 >= 28 except (28,28,21): 9.5e-4.
 * The saddle estimate exp(-(d lam)^2/|F''|) is larger than the error in 14 of the 15 shapes, but not in (44,44,33), F(th) = -8.0: error 1.7e-4, estimate 1.2e-4. It is a guide for the rate and not a bound; the proof has the additional factor e^{2|F(th)|}.
 * The law itself: pinch4.out (registered in advance).
## Weak points for a referee
 1. Lemma 11 (c): the bound of (1+gB)^{-1} is argued by localisation; the numerical values agree, constants are not computed.
 2. Lemma 9: levels on T for the three non-critical products use continuity from x = 0 only; hence d must be small, and f_1, f_2 are close to the neck on the scale N.
 3. Constants (d, eps, kappa) are not explicit.
