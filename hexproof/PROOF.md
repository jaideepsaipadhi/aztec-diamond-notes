# Height at the centre of the regular hexagon (one angle per strand family): discrete Gaussian with exponentially small error

**Model.** Regular hexagon of side N, Fock weights in genus 1 (parameters tau, t), angles 1/6, 1/2, 5/6 (the class of Kuijlaars and van Horssen–Kuijlaars, arXiv 2611.24278). f0 = central face, h = height at f0.
R(u) = prod_k (Eh(al_k,u)/Eh(al_k+1,u))^{s_k}, s=(-,+,-), on the double cover C/(2Z+i tau Z). Poles of R: q=(1/6,3/2,5/6); zeros: p=(7/6,1/2,11/6).
F_x(u) = log|R(u)| + sum_k x_k log|E(al_k,u)|: level at the point x = n/N. M = value of log|R| at q_k+i tau/2.
Th_l(v) = sum_k exp(l k - (2 pi/tau)(k+v)^2), z_N = -t+N/2.

**Two explicit conditions on tau** (checked numerically, not proved, for tau = .1 ... 1; (C1) fails for the straight loops used here at tau = 1.6):
(C1) on each ray s(-1,-1,2), 0<=s<=1/2 (and rotations): min F on Re u = q_i, q_j > max F on Re u = p_i, p_j, where i,j are the two equal coordinates. The difference is concave in s, so only s=0 (value 2M) and s=1/2 matter.
(C2) min over Re u=1/3 of 2(l(1/2)-l(1/6)) > X, l(a)=log|E(0,a+iv)|, X = l(1/3)-l(0) at v = tau/2.

**Theorem H.** Under (C1), (C2) there are l0, kappa > 0, an analytic C(l), not depending on N, and integers m_N with, for complex |l| <= l0,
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
* |l| is small in the theorem; the numbers for l=.5, 1 suggest it holds there too. Large tau (small gap) needs better loops than straight ones.
* Faces other than f0 in the facet, other angles, hexagons that are not regular, other polygons.
* Dents at a corner, or with s_b = s_w; several dents; notches.
* Not refereed by anyone outside this project.

# Boundary dents on the regular hexagon
Remove one black vertex b on a side n_i=N and one white vertex w on a side n_j=-N. For x_b=b/N fixed, F_b has one zero s_b on the outer oval between the two neighbouring zeros p of R (it is a maximum there); F_w has one zero s_w between two poles q (a minimum). A = F_b(s_b), B = F_w(s_w).
**Two types.** All symmetries used: rotation; u->2/3-u with n->-n (exchanges colours); u->1/3-u (exchanges n_2,n_3). So take b on n_1=N. For w on the adjacent side n_2=-N: the pair is NEAR if s_w < s_b (both close to the common corner), CROSSING if s_b < s_w. Mirror image for n_3=-N. Pairs on opposite sides are always CROSSING.
**Condition (C3)** for x_b and x_w (levels_dent3.py, "singles" and D0, D1): (a) on the vertical loop through s_b, suitably deformed, F_b >= A with equality only at s_b; (b) every other loop needed for the zeta circle has min F_b > A;
(c) for b in chart i and w' on the rays of step 3, some loop in the two cells next to p_i has max(F_{w'}-F_b) < phi(s')-A. The same for w with signs reversed. Checked numerically for tau=.1 ... .8 for all sampled positions up to 2% from a corner, tau=1 up to 5%.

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
