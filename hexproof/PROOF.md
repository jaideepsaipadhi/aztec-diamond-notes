# Height at the centre of the regular hexagon (one angle per strand family): discrete Gaussian with exponentially small error

**Model.** Regular hexagon of side N, Fock weights in genus 1 (parameters tau, t), angles 1/6, 1/2, 5/6 (the class of Kuijlaars and van Horssen–Kuijlaars, arXiv 2611.24278). f0 = central face, h = height at f0.
R(u) = prod_k (Eh(al_k,u)/Eh(al_k+1,u))^{s_k}, s=(-,+,-), on the double cover C/(2Z+i tau Z). Poles of R: q=(1/6,3/2,5/6); zeros: p=(7/6,1/2,11/6).
F_x(u) = log|R(u)| + sum_k x_k log|E(al_k,u)|: level at the point x = n/N. M = value of log|R| at q_k+i tau/2.
Th_l(v) = sum_k exp(l k - (2 pi/tau)(k+v)^2), z_N = -t+N/2.

**Two explicit conditions on tau** (PROVED for 0 < tau <= 1, see "Proof of the level conditions" at the end; (C1) fails for the straight loops used here at tau = 1.6):
(C1) fails for the straight loops used here at tau = 1.6):
(C1) on each ray s(-1,-1,2), 0<=s<=1/2 (and rotations): min F on Re u = q_i, q_j > max F on Re u = p_i, p_j, where i,j are the two equal coordinates. The difference is concave in s, so only s=0 (value 2M) and s=1/2 matter.
(C2) min over Re u=1/3 of 2(l(1/2)-l(1/6)) > X, l(a)=log|E(0,a+iv)|, X = l(1/3)-l(0) at v = tau/2.

**Theorem H.** Let 0 < tau <= 1 (or any tau with (C1), (C2)). There are l0, kappa > 0, an analytic C(l), not depending on N, and integers m_N with, for complex |l| <= l0,
  E e^{l h(f0)} = C(l) e^{l m_N} Th_{l'}(z_N)/Th_0(z_N) (1+O(e^{-kappa N})),  l' = l or -l according to the orientation of h (in the code: -l).
So for N of fixed parity h(f0)-m_N converges in law with exponentially small error, and between the two parities the shift moves by 1/2.

## Proof
**1. Charts.** P_l(b,w): double contour formula of hexinv.py, zeta round p_i with i=argmin n(b), eta round q_j with j=argmax n(w), kernel S_l = Th_l(z+(eta-zeta)/2)/(Th_l(z) Eh(zeta,eta)), plus the single integral when b is beyond w in both directions i,j.
For fixed zeta the kernel functions satisfy sum_b K(w,b) g_b(zeta) = 0 (Fay). Hence (KP)(w,.) = 1 for every w whose neighbours lie in one chart. At a side n_i=-N of the hexagon the missing neighbour has zeta-exponent n_i+N = 0 at p_i, so its P vanishes and the
identity persists. Every other row lies on one of the three rays where two coordinates tie for the minimum (or at the centre).
**2. Twist.** Th_l(v+1) = e^{-l}Th_l(v) up to orientation, and the three circles p_i seen from q_j sit at q_j-1/3, q_j+1/3, q_j+1. So for columns in chart j, P_l inverts K with a cut (weights e^{+-l}) along the ray between the charts at q_j-1/3 and q_j+1. The three choices of ray, and the straight cut
(m,-m,0), are gauge equivalent, with factors e^{+-l}.
**3. Rows on a ray.** Row w on the ray with ties i,j: by step 1 the sums over the neighbours in the two charts are opposite, and with the sign change of Eh under u->u+2 the row equals (integral over V_{q_i}) - (integral over V_{q_j}), V_a = vertical loop Re u = a. The eta circle round q_k is a difference of loops V_{p}, V_{p'}.
Moving the loops there costs residues at zeta=eta, where R^N cancels and S has residue 1 (or e^{+-l}): these do not depend on N or z. Result: E = K_l P_l - 1 = E^dbl + E^loc,
 |E^dbl(w,w')| <= C exp(N(e(s') - zeta(s))), e = max F on the eta loops, zeta = min F on the zeta loops, zeta(s)-e(s) >= gap > 0 by (C1);
 E^loc = 0 for both on the same ray away from f0; on different rays a single integral over a loop that can be put on the line half-way between two angles: |E^loc| <= C exp(-c(|w|+|w'|)), and with (C2) c beats the growth of the weight below.
In the norm with weight exp(N phi(s)), phi(s) = X s, which lies strictly between e(s) and zeta(s), E^dbl is O(e^{-kappa N}).
**4. l=0.** The three charts may be centred at any c with |c| <= delta N instead of 0 (gap/2 is left, by continuity), a different c for each column. With c at distance >= delta N/2 from the column E^loc is O(e^{-kappa N}) too. So K^{-1} = P^{(c)}(1+O(e^{-kappa N})) in the weighted sense; near the centre K^{-1} is the single integral, i.e.
the inverse of the infinite gas lattice, up to e^{-kappa N}: it carries no information on z_N.
**5. Small l.** Fix R. Use as columns of the approximate inverse K^{-1}(.,w') for |w'| < R and P_l(.,w') for |w'| >= R. Error matrix: (e^{+-l}-1) K K^{-1} on the cut for the near columns, i.e. O(|l|); O(e^{-cR}) + O(e^{-kappa N}) for the far ones. Take R large, then |l| small: Neumann series. No numerical smallness is used.
**6. Trace.** d/dl log det K_l = sum over cut edges of K_l(w,b)K_l^{-1}(b,w). On the straight cut all blacks (m+1,-m,0) are in zeta chart 2 and all whites (m,-m-1,0) in eta chart 1. Fay's identity in the form K(w,b) g_w(eta) g_b(zeta) = H_f - H_f' (f,f' the faces of the edge) telescopes the sum over m >= R:
the single integrals give an integer, the term at the boundary face (N,-N,0) vanishes (no pole in eta left), and what remains is the double integral of (R(eta)/R(zeta))^N S_l H_{f_R}. H has a simple pole at zeta=eta as well, so moving the loops apart leaves e^{-kappa N} plus a residue of a DOUBLE pole on one vertical loop:
 int du/(2 pi i) [ N R'/R + (1/2) d_v log Th_l(z) + terms depending only on f_R ] = const_R + N const + (tau/4 pi) d_v log Th_l(z).
**7.** From the definition of Th: -(tau/4 pi) d_v log Th_l(v) = <k>_l + v = d_l log Th_l(v) + v. So the trace is, up to sign, d_l log Th_l(z_N) + const + integer.
**8. Remaining terms.** (i) near columns m < R: local, N-independent up to e^{-kappa N}. (ii) the correction sum over the cut of K_l P E (1+E)^{-1}. Along the whole cut, also in the rough region: F_x = 0 on Re u = 1/3, because u -> 2/3 - conj(u) changes the sign of F_x for x = x1(1,-1,0); and F_x on Re u = -1/6 does not depend on x1 and is <= -M.
The circle round q_1 is the difference of these two loops, so its level is <= 0, and by the reflection the level of the zeta circle round p_2 is >= 0. Hence the parts of P E that see the finite size are <= C e^{N(e(s)-zeta(s))} <= C e^{-gap N}, and what is left is local, decays exponentially and does not depend on N or z_N.
So d_l log E e^{l h} = c(l) + integer + d_l log Th_{+-l}(z_N) + O(e^{-kappa N}). Integrate from 0. QED

## Checks (all outputs in this folder)
* steps.out: levels of step 8 (1e-14), gap g(s), and the error matrix: nonzero only on the rays; same ray 1e-9...1e-12, falling with N; different rays unchanged between N=6 and N=9 and decaying with distance.
* steps2.out: (C2) for tau=.05...1.4; twisted error matrix (one orientation decays with the distance of the column, the other blows up); step 6-7: telescoped sum + <k>_l is constant mod 1 in N, .19840972 for N=9...12, for l=0,.5,1.
* twist.out: the theorem itself by exact determinants; prediction committed (2271778) before the run. log error at most 5e-5 for N=7, 7.2e-6 for N=8, 12 cases, l = +-.5, 1. Free choices: sign and integer label.
* ingred.py: Fay identity of step 6 (4e-14).

## Not covered
* (|l| small: removed later, see Theorem L.) Large tau (small gap) needs better loops than straight ones.
* Faces other than f0 in the facet, other angles, hexagons that are not regular, other polygons.
* Dents at a corner, or with s_b = s_w; ties between matchings; notches.
* Not refereed by anyone outside this project.

# Boundary dents on the regular hexagon
Remove one black vertex b on a side n_i=N and one white vertex w on a side n_j=-N. For x_b=b/N fixed, F_b has one zero s_b on the outer oval between the two neighbouring zeros p of R (it is a maximum there); F_w has one zero s_w between two poles q (a minimum). A = F_b(s_b), B = F_w(s_w).
**Two types.** All symmetries used: rotation; u->2/3-u with n->-n (exchanges colours); u->1/3-u (exchanges n_2,n_3). So take b on n_1=N. For w on the adjacent side n_2=-N: the pair is NEAR if s_w < s_b (both close to the common corner), CROSSING if s_b < s_w. Mirror image for n_3=-N. Pairs on opposite sides are always CROSSING.
**Condition (C3)** for x_b and x_w (levels_dent3.py, "singles" and D0, D1): (a) on the vertical loop through s_b, suitably deformed, F_b >= A with equality only at s_b; (b) every other loop needed for the zeta circle has min F_b > A;
(c) for b in chart i and w' on the rays of step 3, some loop in the two cells next to p_i has max(F_{w'}-F_b) < phi(s')-A. The same for w with signs reversed. PROVED for tau <= 1/2 and both dents at distance (in units of the side) >= d0 = 4r/(1-r)^2, r = e^{-2 pi/(3 tau)}, from the corners (d0 = .0037, .039, .063 at tau = .3, .45, .5), and for tau <= 1 for dents near the middle of the sides; numerically it holds in a larger range (levels_dent3.out, sanity_a.out).

**Theorem I.** Assume (C1)-(C3), |l| <= l0. Then E' e^{l h'}/E e^{l h} = K_l^{-1}(b,w)/K^{-1}(b,w) (up to e^{l integer}) equals
 NEAR: 1+O(e^{-kappa N}): the law of the central height does not change, up to an integer.
 CROSSING: I_l/I_0 (1+O(e^{-kappa N})), I_l = double integral over the loops through s_b, s_w; I_l/I_0 -> Th_l(z+(s_w-s_b)/2) Th_0(z)/(Th_0(z+(s_w-s_b)/2) Th_l(z)): the shift of the discrete Gaussian moves by (s_w-s_b)/2.
*Proof.* K_l^{-1} = P(1+E)^{-1} with E as in Theorem H (columns w in chart form).
1. P_l(b,w). Take the circle round p_2 as V_{q3} - V_{s_b} and the circle round q_1 as V_{s_w} - V_{p3}. In adjacent position the formula has a single integral. If s_w < s_b the circles are disjoint and it stays. If s_b < s_w the loops have to be exchanged, and the residue at zeta=eta cancels it exactly.
2. Size. The double integral over the two saddle loops is c N^{-1} e^{N(B-A)}(1+o(1)), c != 0: all theta factors are positive at real points, and Th_l(z+..) != 0 for small |l|. The remaining loops are smaller by (b). In the NEAR case the single integral does not contain l and is of size N^{-1/2} e^{N g},
 g = min over real u in (s_w,s_b) of F_w-F_b > B-A, because F_w >= B and F_b <= A there, with equality at different points. So it dominates exponentially.
3. Corrections. P(b,w') has a double part <= e^{N(e(s')-A)} and a single part <= e^{N(phi(s')-A-kappa)} by (c): the single integrals of row b only use the cells next to p_i. Likewise E(w'',w) <= e^{N(B-phi(s'')-kappa)}. (1+E)^{-1} is bounded in the weighted norm, so the total correction is <= e^{N(B-A-kappa)}, smaller than step 2 in both cases. QED

**Checks.** dents_hex.out, dents_hex2.out, dents_blind.out: exact solves against P_l/P_0, 24 new pairs at N=9: worst 6e-4, error falls with N in every case.
regimes.out: NEAR: misfit of "no shift" falls to 5e-10 (tau=.45) or below 1e-14 (tau=.3) at N=64 for pairs well inside the regime, slower near s_b=s_w. shiftlimit.out: CROSSING: leading order .0019 at N=256 in the worst case (it first rises, then falls), 6 to 100 times better when every level k gets its own saddle.
**Failed prediction.** The rule pre-registered in b3c303d had the two regimes interchanged for adjacent sides (the single integral had been forgotten in step 1). The run refuted it: "no shift" missed by up to .2 where I had predicted it. The rule above was corrected afterwards; regimes.out is a test after the fact. The full formula P_l/P_0, registered in the same script, passed.

# Proof of the level conditions (ineq.py)
Put r = e^{-2 pi/(3 tau)}, L = log(1/r), y = v/tau, c = cos 2 pi y, l_k = log|1-r^k e^{2 pi i y}|, c_k = 2 if 3|k and -1 otherwise. By Jacobi's transformation, exactly,
 Y := log|R| on Re u = q_i = L/4 - l_0 - 2 sum (-1)^k l_k = L/4 + sum_n cos(2 pi n y)/n a(r^n), a(x) = (1-x)/(1+x);
 X_ := log|E(0,iv)/E(0,1/3+iv)| = -L/3 + l_0 + sum c_k l_k = -L/3 - sum_n cos(2 pi n y)/n b(r^n), b(x) = (1-x^2)/(1+x+x^2);
 Z := log|E(0,1/2+iv)/E(0,1/6+iv)| = L/6 + sum_j (2 l_{3j+3/2} - l_{3j+1/2} - l_{3j+5/2}).
M = Y(1/2), X = -X_(1/2). Y > 0 for every tau: log|R| vanishes on the two symmetry lines Re u = 0, 1/3 and has only a positive pole in between (maximum principle). So M > 0.
Loop identities: on the ray s(-1,-1,2), F = Y - s X_ on Re u = q_1 and q_2, F = -Y - s X_ on Re u = p_1 and p_2.
For b = (1,x,-1-x): F = Y-(1+x)X_ on Re u = q_3, F = Y + x X_ on Re u = q_2; for w' on the rays: F_{w'}-F_b = (w'_2-x) X_ on Re u = p_2 (R cancels).
**(C1).** Let W = X_(1/2) - X_(y) >= 0 (X_ decreases in c). zeta level: Y - sX_ >= M + sX. eta level: -Y - sX_ = sX - (Y - sW) and Y - sW >= M: linear in s, true at s=0 (Y increases in c), and at s=1/2 because Y - W/2 increases in c. So the gap is exactly 2M.
 The three monotonicities, after multiplying d/dc by the positive factor 2(1-c) or 4(1-c), are inequalities 1 + (1-c) sum e_k r^k/(1-2 r^k c + r^{2k}) > 0 with bounded e_k; proved for r <= e^{-2 pi/3}, -1 <= c <= 1 by interval arithmetic with an explicit tail bound.
**(C2).** Z increases in c, because 2r(1+sqrt r)^2/(1-r^{3/2})^2 < 1; so the minimum is at y=1/2, where 2Z - X = log 2 + sum c_k log(1+r^k) - 2 sum(...) > 0 (interval arithmetic in sqrt r).
**(C3a).** On the straight loop through s_b, dF/dc < 0 if in the alternating sum over the poles seen from s_b every negative term is smaller than the positive one before it. All pairs are clear for r <= .15 except p_2,q_3, which needs (1+x)/(2+x) > r(1+rho)^2/(1+rho r)^2, rho = e^{-2 pi(1/2-s_b)/tau} <= 1;
 1+x >= d0 suffices. At x=-1/2, rho = r and it holds for all tau <= 1 (also: F = Y + X_ there, decreasing in c).
**(C3b).** Need A(x) < M + (1+x)X. A is convex in x (a maximum of linear functions), the right side linear: check x=-1/2, where A < -L/12+3r^2 < 0, and x -> -1, where A -> L/12 - sum(2(-1)^k - c_k) log(1-r^k) < M for tau <= 1/2 (interval arithmetic; margin .02 at tau=1/2; for r < 1e-6 it is L/6 > log 2 + O(r)).
**(C3c).** By the last loop identity and w'_2 = -s on the two rays that matter, it is enough that A < |x| X; again convex against linear, same endpoints, tau <= 1/2. White dents: mirror u -> 2/3-u. x > -1/2: mirror u -> 1/3-u. QED
The three interval-arithmetic steps (python-flint balls, bisection) are computer-assisted.

# Several pairs, all crossing
**Theorem J.** Under the conditions of Theorem I, k black and k white dents with distinct s_b's, distinct s_w's, every pair (b_i,w_j) CROSSING. Then E' e^{l h'}/E e^{l h} = det I_l(b_i,w_j)/det I_0(b_i,w_j) (1+O(e^{-kappa N})), with one fixed lift of every pole for all entries, and the shift of the discrete Gaussian moves by sum(s_w-s_b)/2.
*Proof.* The ratio is a ratio of k x k minors of K_l^{-1} and K^{-1}. By Theorem I each entry is N^{-1} e^{N(B_j-A_i)} times a quantity with relative error e^{-kappa N}. Rows and columns are scaled out; Fay's determinant identity on the cover turns the limit of the scaled determinant into a nonzero product of prime forms times
 Th_l(z+sum(s_w-s_b)/2)/Th_l(z), which is not 0. So the relative error of the determinant is still O(e^{-kappa N}). QED
**Tests, including two failures.** pairs_blind.py (registered) FAILED: misfit up to .1 at N=9. I blamed the choice of lifts; pairs_blind2.py (registered) FAILED in the same way, so that was not the cause (a common lift is still needed in general). pairs_diag.py: the entries are right to 1e-5...1e-4, but for odd N and those t the determinant cancels
 to 1e-5...5e-4 of its products, which magnifies the error; the constant in O(e^{-kappa N}) is large there. pairs_blind3.py (registered; even N, N=4 dropped because two dents coincide): passed, 12 cases, misfit at most 4e-5 at N=10 and falling. These layouts have an almost integer total shift, so they test the determinant formula and hardly the value of the shift.

# Mixed dents
For a NEAR pair (b,w) at a corner put g = min over real u between s_w and s_b of (F_w-F_b)(u) and r(b,w) = g-(B-A) > 0.
**Lemma (size of the single integral; also used in Theorem I, step 2).** Under the distance condition of (C3) the single integral G(b,w) of a NEAR pair is c N^{-1/2} e^{N g}(1+o(1)), c != 0. *Proof.* Take the corner (1,-1,0), distances d_b, d_w (both <= 1/2 for a NEAR pair). The integrand on the vertical line through the minimiser u0 has
exponents -d_w at al_1, -d_b at al_2, d_b+d_w at al_3. As in (C3a) its modulus is largest at the real point if min(d_b,d_w)/(d_b+d_w) >= 4r/(1+r)^2. With d0 <= d <= 1/2 the left side is >= d0/(d0+1/2) >= d0 >= 4r/(1+r)^2. The other loop of the circle round p_2 can be taken on Re u = al_3, where the integrand has a zero;
its level is <= (d_b+d_w) max X_ = -(d_b+d_w) X. And g >= 0: for real u between 1/6 and 1/2 the distance (mod 1) to al_3 = 5/6 is >= 1/3 and the distances to al_1, al_2 are <= 1/3, while log|E(0,a)| increases for real 0 < a <= 1/2. So that loop is exponentially smaller. QED (gsize.py agrees: margin >= 1.1 per unit of d_b+d_w for tau <= 1/2.)
**Theorem K.** One-angle class, dents as in Theorem I with distinct saddles, any numbers of NEAR and CROSSING pairs, on any sides. Suppose one partial matching of NEAR pairs maximises the sum of r (no tie). Then the matched dents have no effect on the law of the central height (up to an integer), and the others move the shift by sum(s_w-s_b)/2, with error O(1/N) for the shift formula.
*Proof.* K_l^{-1}(b_i,w_j) = I_ij(l) + G_ij + O(e^{N(B_j-A_i-kappa)}), G_ij = 0 unless the pair is NEAR; G does not contain l. Expand the determinant over the rows S and columns T taken from G: sum of +-det G_{ST} det I_{S^c T^c}(l). After scaling out e^{N(sum B - sum A)}, det G_{ST} is at most of size e^{N max sum r}, and for the unique best matching exactly of that order.
In its complement all pairs are CROSSING: a NEAR one could be added and would raise the sum. So Theorem J applies to det I_{S^c T^c}. All other terms are smaller by e^{-kappa N}, and det G_{ST} cancels in the ratio. QED
**Tests.** mixed_blind.py (registered) missed its criteria: exact solves above the threshold in 2 of 10 cases at N=10, and in L1, t=.1 still .10 off at N=512 (halving with N); it also hardly separated the alternatives. mixed_blind2.py (registered; t tuned by the rule itself so that the alternatives differ): passed.
Misfit of the rule at N=1024: .0000 .0067 .0034 .0169 .0012 (five layouts, 2 or 3 pairs), alternatives with a different limit: .062 to .332. Exact solves at N=10: at most 8.6e-3 in the three well-conditioned layouts; the two ill-conditioned ones (cond < .001) give .095 and .012 and were not counted, as registered.

# All twists: the full law of the central height
**Theorem L.** Let 0 < tau <= 1. There are integers m_N and an entire, 2 pi i-periodic function C(l), the same for even and odd N, such that for every compact set D of complex l there is kappa_D > 0 with
  E e^{l(h(f0)-m_N)} = C(l) Th_{l'}(z_N)/Th_0(z_N) + O(e^{-kappa_D N}) uniformly on D  (l' = +-l as in Theorem H).
So along each parity h(f0)-m_N converges in total variation, with exponentially small error, to a log-concave law on Z with tails lighter than any exponential. For dents (range of Theorem I, no ties) the same holds for all l: K_l^{-1} minors as in Theorems I, J, K, and the limit law is C(l) Th_{l'}(z')/Th_0(z'), z' the shifted parameter, with the SAME C.
*Proof.* Write f_N(l) = E e^{l(h-m_N)}.
1. (A good real twist.) Fix L > 0 and a thin complex neighbourhood U of [0,L+1] on which Th_l(z_N) has no zero for either parity (it is positive for real l). Form the approximate inverse of step 5 of Theorem H for l in U: columns K^{-1}(.,w') for |w'| < R, P_l(.,w') for |w'| >= R, with R = R(U) so large that the far columns of E_l are small. The near columns are finitely many and need not be small.
E_l is trace class in the weighted space, analytic in l, and converges uniformly on U as N -> infinity (its parts that see N are O(e^{-kappa N}), the rest does not depend on N or its parity). So det(1+E_l) converges uniformly to an analytic function D(l). At l=0 the near columns of E_0 vanish, so D(0) != 0 and D has isolated zeros. Choose real L' in (L,L+1) with D(L') != 0.
2. (Uniform bound.) At l=L' the inverse (1+E)^{-1} is bounded uniformly in N, so steps 6-8 of Theorem H apply there and give |(log f_N)'(L')| <= B. For real l, (log f_N)'' is a variance, so (log f_N)' is increasing; hence log f_N(L') <= L'B. The same at some -L''. Since |f_N(l)| <= f_N(Re l) <= f_N(L')+f_N(-L''), the f_N are uniformly bounded on the strip |Re l| <= L.
3. (Propagation.) On |l| <= l0 Theorem H gives f_N = F + O(e^{-kappa N}) along each parity, F the limit. By step 2 the f_N are a normal family on |l| < L, and Hadamard's three circles theorem gives f_N - F = O(e^{-kappa_rho N}) on |l| <= rho < L. L is arbitrary, so F is entire.
4. (C is entire.) C = F Th_0(z)/Th_l(z) for either parity. The zeros of l -> Th_l(z) are where e^{l-4 pi z/tau} = -e^{(2 pi/tau)(2j+1)}. Replacing z by z+1/2 moves them by 2 pi/tau, half their spacing: the two parities have no common zero, so C has no pole. Periodicity: h is an integer.
5. (Total variation.) P(h-m_N=k) is a Fourier coefficient of f_N on the imaginary axis, so each converges exponentially fast; the bound of step 2 with large L controls the tails.
6. (Log-concavity, at every finite N.) If h_1, h_2 are height functions of tilings with h_1(f0)=k-1, h_2(f0)=k+1, then min(h_1+1,h_2) and max(h_1+1,h_2)-1 are height functions of tilings with value k at f0, and together they use the same dimers. The four functions theorem (Ahlswede-Daykin) on the lattice of height functions gives P(k-1)P(k+1) <= P(k)^2.
7. (Dents.) Theorem I-K ratios are bounded at l=L' by the same argument, so steps 2-3 apply to the damaged hexagon. QED
**Tests.** alltwist.py (registered): the Laurent coefficients of C from N and N+1 on |q|=1. tau=.3, .45: difference 2e-10 ... 1e-5 at (9,10), and below the registered 1e-3 at (8,9). tau=.6 MISSED the threshold: 1.41e-3 at (8,9); it keeps falling, 4.7e-4 at (11,12) (alltwist2.out).
Dent formula at l = 2.5i, 3i, 3: relative error 8e-6 ... 6e-4 (crossing) and 8e-9 ... 5e-8 (near) at N=10.
All computed c_j are >= 0 up to the finite-N error; proved in Theorem M below.

# The height field near the centre: gas field plus an independent discrete Gaussian
**Theorem M.** Let 0 < tau <= 1. Along each parity of N the field (h(f)-m_N), f in any finite set of faces near the centre, converges in law (exponentially fast) to
  h(f) = L + Y(f),
where Y is an integer-valued field determined by the infinite gas dimer measure (it does not depend on N or its parity), and L is INDEPENDENT of Y with exactly the law P(L=k) = e^{-(2 pi/tau)(k+z)^2}/Th_0(z), z = -t+N/2 (up to orientation and an integer). In the range of Theorem I, dents change only z.
In particular C(l) of Theorem L is, up to e^{l integer}, the generating function of Y(f0), so its coefficients are >= 0.
*Proof.*
1. (Several faces.) For faces f_0,...,f_k near the centre and twists l_i with sum l, run finite cuts from f_i to f_0 and one cut with weight e^{l} from f_0 to the boundary. The finite cuts change K_l in finitely many entries near f_0, so E e^{sum l_i h(f_i)}/E e^{l h(f_0)} is a finite determinant in entries of K_l^{-1} near f_0. These converge exponentially fast to limits that do not see N
 (Theorems H, L). Hence E e^{sum l_i (h(f_i)-m_N)} -> C(l_0,...,l_k) Th_l(z)/Th_0(z), C independent of the parity. In particular gradients (sum l_i = 0) have a limit law without z: the gas measure.
2. (Averages.) Cov(h(f)-h(f'),h(g)) = O(e^{-c dist}) for neighbours f,f' far from g: write both as sums over cuts that keep away from each other; the kernel decays exponentially, and pairs far out contribute O(e^{-MN}) by the level estimate on the cut (Addendum 1). So Cov(h(f),h(g)) tends exponentially fast to a constant as |f-g| -> infinity, and Var h(f) is bounded.
 Let S_m be m CONSECUTIVE faces on the line (j,-j,0) and A_m the average of h over S_m. Then A_m is a Cauchy sequence in L^2 of the limit law; the limit A does not change if the sets are translated.
3. (A = a + integer.) e^{2 pi i A_m} = e^{2 pi i (A_m-h(g))}, g in S_m, is a function of the gradient near S_m. Take two sets far apart: both variables approximate e^{2 pi i A}, and their covariance tends to 0 by decay of correlations (the weights are periodic, so sets can be moved by periods). Hence |E e^{2 pi i A}|^2 = E|e^{2 pi i A}|^2 = 1 and e^{2 pi i A} is constant. Put L = A - a, a constant.
4. (Generating function of A.) First N -> infinity with m fixed, then m -> infinity; there is no other limit. Give each face of S_m the twist l/m, cut along the line, so the weight on the cut grows in m steps from 1 to e^{l}. Let theta(j) be the exponent of the cut weight at position j (0 before S_m, l after it), |theta(i)-theta(j)| <= |l| |i-j|/m.
 Approximate inverse: for columns w within distance R of the centre, K^{-1}(.,w) with the gauge factor that turns it into the inverse for a constant cut weight e^{theta(j(w))} on the whole line (j(w) = nearest position); for the other columns P_l. The only wrong rows for a near column lie on the line, and there the error is
 (e^{theta(i)-theta(j(w))}-1) K K^{-1} = O(|l|/m) |i-j| e^{-c|i-j|}: row sums O(|l|/m). Far columns contribute O(e^{-cR}); take R = m^2.
 Trace formula: d/dl log E e^{l A_m} = (1/m) sum_i <h(f_i)>, and <h(f_i)> is a sum over the edges of the line beyond f_i. Main term: gas densities up to distance R (no l: the gauge cancels on the diagonal) plus the telescoped rest, <k>_l + const. Corrections: the part linear in the error matrix is l v_m' + O(l^2/m^2) per edge, with v_m' free of l;
 the quadratic part is O(l^2/m^2) per edge. Both kinds are of this size only on the O(m) edges within or near S_m and decay away from it, so their total is O(1/m). Hence log[E e^{l A_m} Th_0/Th_l] = a_m l + v_m l^2/2 + O(1/m) uniformly for l in a small disc, and by L^2 convergence and the uniform exponential moments of Theorem L
   E e^{lA} = e^{a' l + v l^2/2} Th_l(z)/Th_0(z), first near 0, then for all l since both sides are entire.
5. (v = 0.) L is an integer, so E e^{lL} is 2 pi i-periodic; so is Th_l(z). Hence (a'-a) l + v l^2/2 changes by a constant in 2 pi i Z under l -> l+2 pi i for all l. This forces v = 0 and a'-a an integer. So L has the law stated.
6. (Independence.) Let Phi = exp(sum mu_j h(g_j)) with sum mu_j = 0 be a gradient observable near f_0, and take S_m (and the cut) far from the g_j. Then E Phi e^{l A_m}/E e^{l A_m} is a finite determinant in entries of the twisted inverse near the g_j, which differ from the untwisted ones by O(e^{-c dist}). In the limit E Phi e^{lA} = E Phi E e^{lA}. So L is independent of all gradients.
 Y(f) := h(f) - L = (h(f)-A) + a is a limit of gradient observables, hence independent of L, and does not see N. QED
**Tests.** joint_blind.py (registered): exact joint law of the heights at distance d against L+Y_0, L+Y_d with Y_0,Y_d independent, N=12,13. TV at d=4: 7e-7 ... 3.4e-4. Dropping the common L: up to .11. Cov - Var L falls with d (d<=3). The registered decay (monotone in d, factor 5 from d=1 to 3) held for tau=.45 and FAILED for tau=.6
(2.9e-3, 3.3e-3, 5.6e-4 for t=.15; factor 4.5 for t=.3): the correlation length is longer there. The theorem claims no rate, so this is a miss of my guess, not of the statement.

# Addendum: three omissions found in a hostile read
**1. Rows on the straight cut.** Steps 5 and 8 of Theorem H and Theorem M use rows on the line x(1,-1,0), which is not a junction ray, without stating their weight. Give them weight phi = 0. Needed: zeta level >= 0 and eta level <= 0 there, for x of either sign, and local parts decaying at least like e^{-|x|XN}.
All three are identities: F_x = 0 on Re u = 1/3 and Re u = 4/3; on Re u = 5/6 it is Y >= M, on Re u = -1/6 it is -Y <= -M; and F_0-F_x = |x| X_ <= -|x| X on Re u = al_2 (x>0) or al_1 (x<0). (cutweights.out: 1e-15.) An entry between a cut row and a near column is then O(e^{-MN}) plus local, and between a J row and a far column on the cut O(e^{-MN}).
**2. Dents and near columns.** Theorem I uses the approximate inverse of step 5 of Theorem H, whose near columns are K^{-1}(.,w'), but its step 3 bounds only P_l(b,w'). The bound |K^{-1}(b,w')| <= C e^{N(phi(s')-A-kappa)}, w' near the centre, is Theorem I's own argument at l=0 with the charts moved as in step 4 of Theorem H: there the error matrix is O(e^{-kappa N}), only P-columns occur, and
the levels change by O(delta). Same for white dents.
**3. Order of limits in Theorem M, step 4.** The first version took the faces at large mutual distance D and let D, m -> infinity together without control of D/m. Not needed: consecutive faces work, and one limit remains (text above changed). Exact check, avg_check.out: m v_m stays between .04 and .11 for m = 2...9, the non-quadratic part falls from 8e-4...7e-3 (m=2,3) to about 1e-4...2e-4 (m=9), equal for N = 14 and 15.

# Perfect t-embeddings of the weighted hexagon
Berggren-Nicoletti-Russkikh (arXiv 2408.05441) construct the perfect t-embedding of the reduced uniform regular hexagon (outer degree six). Notation as there: corner blacks b_i (here n_i=-N+1), corner whites w_j (n_j=N-1), R = inverse Kasteleyn matrix, w = e^{2 pi i/3}, M_ij = R(b_i,w_j).
**Theorem T.** Let the weights of the regular hexagon be invariant, up to gauge, under rotation by 120 degrees (e.g. the one-angle class, all tau, t, N). After a gauge change at the corner vertices M is circulant: M_ii = beta, M_{i,i+1} = a_1, M_{i,i-1} = a_2 with beta < 0 < a_1,a_2. Put mu = beta + a_1 w + a_2 w^2 and
  F(b) = sum_j w^j R(b,w_j),   F(w) = mu sum_i w^i R(b_i,w).
These gauge functions define a perfect t-embedding. The boundary polygon is a hexagon with equal sides |mu|^2 and angles alternating 120 +- 2 phi degrees, phi = arg(-mu), tan phi = sqrt 3 (a_1-a_2)/(2|beta|+a_1+a_2), |phi| < 60 degrees. It is regular iff a_1=a_2, and NOT convex if |phi| > 30 degrees.
*Proof.* Signs: as in their Lemma 3.4. Circulant form: rotation invariance up to gauge makes the invariants of M rotation invariant; the remaining freedom is solved with real cube roots. Since M is circulant, F(b_i) = mu w^i and F(w_j) = |mu|^2 w^j. The boundary edge at b_i is F(b_i).mu w^i = mu^2 w^{2i}, the one at w_j is |mu|^2 w^{2j}: equal lengths, directions alternating by 2 phi.
 Such a hexagon has the symmetry group D_3, hence an inscribed circle. In the origami map the edges become F(b_i) conj(mu w^i) = |mu|^2 and w^j conj(|mu|^2 w^j) = |mu|^2: all on one line, which is the bisector condition; the inner points lie inside because R(b_i,w_j)-edges have positive weight and |phi| < 60. By Theorem 2.6 there (Theorem 4.1 of Chelkak-Laslier-Russkikh) this is a perfect t-embedding. QED
**Theorem P for the hexagon.** With Delta_ij(f) = change of E h(f) when b_i,w_j are removed: T = -sum_ij c_ij Delta_ij, c_ij = mu w^{i+j} M_ij, and O the same with conj(mu w^i) in place of mu w^i (constants, global orientation of h). Proof: Schur complement, as for outer degree four. The same formula holds for any outer degree once gauge coefficients are known.
**Theorem U.** One-angle class, 0 < tau <= 1, f at the centre. With p = (7/6,1/2,11/6), q = (1/6,3/2,5/6) and zh = -t+N/2,
  Delta_ij(f) = -( m(zh+(q_j-p_i)/2) - m(zh) ) mod Z + O(e^{-kappa N}),  m = mean of the discrete Gaussian exp(-(2 pi/tau)(k+.)^2);  M_ij = Th(zh+(q_j-p_i)/2)/Eh(p_i,q_j) up to gauge, (1+O(e^{-kappa N})).
So the gas region collapses to a cusp. By symmetry T sends it to the centre of the hexagon; the shape phi of the hexagon and the value of O at the cusp depend on zh, i.e. on t and on the PARITY of N: there are two limiting surfaces, for even and for odd N.
*Proof.* For a corner vertex the contour round p_i (resp. q_j) contains one simple pole, so P_l(b_i,.) and P_l(.,w_j) are single integrals with the kernel S(p_i,.) resp. S(.,q_j), times constants that cancel in Delta_ij and in the invariants of M. Their levels on the loops of Theorem H are e(s) and zeta(s), so the corrections by E(1+E)^{-1} are O(e^{-gap N}) as in step 8 of Theorem H. The path sum telescopes; the residue on the loop at the inner oval gives the difference of means. QED
**Liquid region: numerical only.** hexsurf.py predicts Delta_ij = -[arg Eh(p_i,c)-arg Eh(q_j,c)]/pi + (L(zh+(q_j-p_i)/2)-L(zh)) Im(c)/(2 pi), c the critical point on the double cover (exactly one in the upper half at every liquid face tried). This is Theorem R with the double cover as curve and six marked points. A proof needs the approximate inverse in the liquid region; not done.
**Tests.** perfect.py: N=4,5,6, several (tau,t): boundary conditions to 1e-15, sum of face areas = area of the polygon, also in the non-convex cases phi = -42.6, 45.3 degrees.
 hexsurf.py (registered): invariants of M at N=16, tau=.3: 7 digits; centre: 9e-10 (N=12), 1.7e-13 (N=16), 2e-15 (N=20): passed, one global sign chosen at N=4. (At N=20,24 the printed formula for the invariants is wrong because zh was not reduced mod 1; the exact values agree with the N=16 formula.)
 Liquid part of the registration: rms*sqrt N < 1.5 held, but the block means did NOT fall (.047 -> .043): the six faces lay next to the arctic curve. Later runs in the interior (hexliq.py, hexliq2.py): tau=.8,.9: rms*sqrt N between .125 and .170 for N=12...36, centre error 4e-2 -> 3e-4 and 8e-2 -> 3e-3. tau=1.8: neither centre (.18 -> .16) nor liquid converges for N <= 30; predicted, since the gap is .0017.
 A second stated expectation, block means at N=36 below 1/3 of N=12, FAILED (about 1/2: they fall like N^{-1/2} too).

# The liquid region of the hexagon (one-angle class)
F_x(u) = log|R(u)| + sum x_k log|E(al_k,u)| on the double cover, x = n/N. For x in the liquid region c(x) is its critical point in the upper half, also c(x) for the critical value; i = argmin x, k = argmax x.
**Conditions**, besides (C1),(C2) (proved for tau <= 1):
(C4) in the liquid region there are a circle round p_i with F_x >= c(x) and a circle round q_k with F_x <= c(x) (each may consist of two loops ending on the inner oval), with equality only at the critical points; in gas and frozen regions the two best levels are separated by a gap.
(C5) in the liquid region -M - x_k X < c(x) < M + |x_i| X (gas, frozen: some level in the gap satisfies this).
**Status: checked numerically, not proved.** (C4): grid of the whole hexagon, tau = .3,.45,.6,.75 (levels_liq.out; coarser also .9, 1.2). (C5): tau = .3 ... .85 (levels_liq.out, c5fine.out: margin .018 at tau=.85); it FAILS from tau about .9 near the middle of the sides (a coarse grid had missed this). The failure is one of the simple bound for the local terms, not evidence against the statement.
**Theorem V.** Assume (C1),(C2),(C4),(C5). Uniformly on compact subsets of the liquid region:
(1) K^{-1}(b,w) near x converges, with error O(N^{-1/2}) after the usual gauge, to the inverse of the ergodic Gibbs measure whose parameter is the image of c(x) in the base curve C/(Z+i tau Z). For the edge b=w+e_i+e_j:
 P(edge) -> -(arg E(al_i,c)-arg E(al_j,c))/pi - (L_tau(t+d(w+e_i))-L_tau(t+d(w+e_j))) Im c/pi mod 1. It does not depend on z_N.
(2) Delta_ij(f) = -[arg Eh(p_i,c)-arg Eh(q_j,c)]/pi + (L(zh+(q_j-p_i)/2)-L(zh)) Im c/(2 pi) mod 1, + O(N^{-1/2}).
(3) So the perfect t-embedding and origami map of Theorem T converge along each parity of N to the surface S_zh given by these functions; it has zero mean curvature in R^{2,2}, the gas region is its cusp, the six frozen corners go to the vertices of the hexagon.
*Proof.* K^{-1} = P(1+E)^{-1} everywhere, E = KP-1 supported on the rows J of the three rays, with the bounds of Theorem H: double parts e^{N(e(s')-zeta(s))}, local parts, weight phi = sX.
 Main term. In the sector (i,k) all rows near f are in zeta chart i, all columns in eta chart k. By (C4) both circles can be moved to the level c(x); what remains is O(N^{-1/2}) and the residue at zeta=eta from conj(c) to c. For P(b,w) this residue (with the single integral of the chart formula) is the local inverse; this is (1). For Delta_ij one factor of each K^{-1} is a residue at the corner poles, the path f+m(e_k-e_i) stays in the sector,
 Fay's identity telescopes the sum, and the residue of the remaining double integral is (2), by the computation of Theorem R.
 Corrections. Let w' in J at position s'. (a) P(b,w'): the double part is <= e^{N(e(s')-c)}; the local part, moved to the loop through al_i, is <= e^{-N(|x_i|-s')X}, because there F_{s'}-F_x = (s'_i-x_i) X_. (b) E(w',w): double part <= e^{N(c-zeta(s'))}; local part, on the loop through al_k, <= e^{-N(x_k+s')X}; it vanishes if w' lies on the ray of k.
 With e(s') = -M+s'X, zeta(s') >= M+s'X and the bounded weighted inverse of 1+E the products are at most e^{-2MN}, e^{N(-M-x_kX-c)}, e^{N(c-M-|x_i|X)}, e^{-N(|x_i|+x_k)X}: all exponentially small by (C5). The same with one factor at a corner vertex, where only the double parts occur. QED for (1),(2).
 (3): zero mean curvature as in Theorem R(3), since the forms are products and c_ij = x_j y_i M_ij. QED
**Space-likeness.** The origami map does not increase distances, so |dO| <= |dT| in the limit. Strict inequality is only checked numerically (hexspace.out: 16 pairs (tau,z), 400 points each: conformality defect 1e-8, form positive, Jacobian of T positive).
**Relation to van Horssen-Kuijlaars (arXiv 2611.24278).** They prove the rough-phase kernel limit for every parameter of their family by Riemann-Hilbert analysis, with the same double cover. (1) is another proof of a statement of that kind, in a smaller range and under conditions checked numerically. (2),(3) and the gas region are not in their paper as far as I know. I have not translated their formula into this notation, so agreement is not checked.
**Tests.** edgeprob.py: exact edge probabilities, tau=.9,.7, N=8...20: rms*sqrt N .22 .22 .20 .16 and .24 .26 .21 .20; without the theta term the error is 2-3 times larger. Two signs were fixed at the first case. Delta_ij: hexliq2.out.
