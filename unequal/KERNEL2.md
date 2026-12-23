# The inverse Kasteleyn matrix beyond the threshold: a genus 2 approximate inverse (tested, not proved)
Setting: TWOGAS.md, BRANCH.md. S = genus 2 double cover with branch point c_0, omega its odd differential (double zeros at c_0, conj c_0), R^N = exp(N int omega).
nu_1, nu_2 = holomorphic differentials with int_{O_i} nu_j = delta_ij, D = int_zeta^eta (nu_1,nu_2); Th_S(v) = sum_k exp(-(1/2)(k+v)^T Q (k+v)); Th_odd = the same sum over k+(1/2,0) with sign (-1)^{k_1}; h^2 = sum_j d_j Th_odd(0) nu_j/du.
**Kernel.** kappa(zeta,eta) = Th_S(z+D)/Th_S(z) * h(zeta)h(eta)/Th_odd(D),   z = -t(1,1)+N(H,-H).
 This is (Szego kernel of S with characteristic z) * sqrt(du(zeta)) sqrt(du(eta)); near the diagonal it is 1/(eta-zeta).
**Approximate inverse.** P(b,w) = the double contour formula of ../hexproof with R^N and the regular kernel replaced by exp(N int omega) and kappa: zeta round p_i (i = argmin n(b)), eta round q_k (k = argmax n(w)), the same single integral, the same signs.
**Why this kernel.** For fixed eta the admissible kernels on S form a two-dimensional space, so residue and multipliers do not fix it. At the centre x=0 the differential omega has a double zero at c_0 in the coordinate s = sqrt(u-c_0): F ~ Re A s^3, a monkey saddle, where the three charts meet.
 But the limit shape is smooth there: the critical value as a function of x is smooth, because grad = log|E(al_k,c(x))| and c(x)-c_0 = s^2 with s ~ x. A smooth liquid kernel ~ 1/(s_1-s_2) requires kappa du du ~ sqrt(s_1 s_2)/(s_1-s_2) ds ds, i.e. the Szego kernel times sqrt(du)sqrt(du). This leaves no freedom.
**Test** (szego2.py, szego2_scale.out; sides (N,N,2N), tau=.4, t=.1,.35; exact inverse in double-double). Gauge-invariant error (1 = size of the entries between adjacent vertices), N = 8, 12, 16, 20:
   gas 1 - gas 1:   2e-3  4e-4  2e-5  9e-6
   gas 1 - gas 2:   1e-4  6e-4  5e-6  2e-5    (size of the entry itself: 4e-2 8e-3 3e-4 8e-4)
   liquid point A - itself: 3e-3 4e-3 (5e-3) 2e-3;   liquid A - liquid C: 5e-2 2e-2 1e-2 9e-3   (sizes 1e-1 ... 4e-2)
   centre - centre: .9 1 .9 1.
 The formula had no adjustable constant. With z shifted by a half period in one or both components the median error is .1 to 100. The error of order 1 at the centre was predicted before the run.
 Not usable: liquid point B for N >= 12 (double precision contour sums; see "precision" in the output). A first run had the sign of omega wrong and a second one inaccurate quadrature.
**Reading.** P is wrong only where the three charts meet: near x=0 the critical values differ by O(|x|^3), so N|x|^3 < 1, i.e. |n| < N^{2/3}. From there the error reaches the gas regions only through exponentially small entries, and the liquid like a power of N.
## Plan for a proof of the two-gas law
 1. Algebra: the integrand is single-valued on S exactly for this z; K P = 1 inside charts (Fay on the base curve only, as before). Expected to be routine.
 2. Levels: on the three rays the zeta/eta levels have a gap g(s) > 0 for s > 0, g(s) ~ s^3 at 0; (C4)-type circles in the sectors. The zero counts on S are those of BRANCH.md. Open.
 3. Centre: replace P for |x|,|y| < 2 eps by a WKB parametrix with smooth phase F_x(c(x)) and amplitude from kappa at the saddles, to any order in 1/N. It should agree with P for eps < |x| < 2 eps up to O(N^{-m}), because there the other saddle contributions are exponentially smaller. Then the error matrix is O(N^{-m}). Open; this is the new idea needed compared with Theorem H.
 4. Trace formula as in Theorem H, with two cuts from the gas regions outwards, which avoid the centre. The double pole gives d_z log Th_S(z): the two-dimensional discrete Gaussian.

# Step 1 (algebra): done
**Proposition.** Let N a_k be integers. On S minus {c_0, conj c_0} the integrand beta_b(zeta) e^{-N int^zeta omega} kappa(zeta,eta) is single-valued in zeta along O_1, O_2, V_1, V_2 if and only if z = -t(1,1)+N(H,-H) mod Z^2, H = (1/2 pi i) int_{V_1} omega; the same in eta. It changes sign round the branch points (hence under u -> u+2 on the outer oval, as in the regular case).
 For this kernel P is defined with contours as in ../hexproof, and K P = 1 in every row whose neighbours lie in one chart, including the sides of the hexagon.
*Proof.* beta_b = th(-t+zeta-d(b)) / prod E(al_k,zeta)^{b_k}, sum b_k = 1: multiplier -1 under zeta -> zeta+1 and -e^{2 pi i t} under zeta -> zeta+i tau, the same for all b. e^{-N int omega}: 1 along O_j (int_{O_j} omega = 0), e^{-+2 pi i N H} along V_1, V_2.
 kappa: along O_j, D changes by an integer vector and Th_S is unchanged; along V_j, D changes by 2 pi i Q^{-1}e_j and Th_S(z+D)/Th_S(D) gets the factor e^{-+2 pi i z_j}. What remains is the sign of the Szego kernel with characteristic 0 in the frame sqrt(du): it is -1 along each of the four closed curves, which are straight (du has constant direction along them), because the characteristic 0 is the spin structure that is antiperiodic along all basis cycles (Fay; Johnson).
 Products: O_j: (-1)(-1) = 1. V_j: (-e^{2 pi i t})(e^{-+2 pi i NH})(-e^{2 pi i z_j}) = 1 iff z_j = -t +- NH mod 1. Near c_0, sqrt(du) = sqrt(2 s ds): sign -1.
 K P = 1 inside charts uses only sum_b K(w,b) beta_b = 0 (Fay on the base curve) under the integral with fixed contours, and residue 1 of kappa on the diagonal; at a side n_i = -N a_i the pole at p_i (resp. at q_k for n_k = N a_k) disappears, as in Theorem H. QED
 (step1check.out: the signs of the individual factors. The comparison with exact inverses tests the whole statement; other shifts fail.)
# Step 2 (levels): what is true, what is proved
On S_+ F_x has, for x != 0 in the liquid region, the saddle c(x), the additional saddle c_0 (from du = 0, with value x.l(c_0)), and critical points on O_1 and O_2.
**(C4')** For x in the liquid region: up to the level c(x) the component of p_i, i = argmin x, in {F_x < level} contains no other p and not c_0; dually q_k above c(x), k = argmax x. (Contact with a hole is allowed: the circle may consist of loops ending on O_1 or O_2.)
 STATUS: numerical (levels2.out). 60 liquid points for each of (tau,a) = (.4,(1.5,1.5,1)), (.4,(2,1.75,1.25)), (.65,(1.5,1.5,1)): no violation beyond .002 (grid error). My first version, "p_i does not touch a hole", is FALSE. The proof for the regular hexagon does not carry over: it used the reflections of the shape.
**(C4'')** = (C4') and: at the level c(x) the component of p_i merges with the component of p_j, j = the middle index (not with p_k). In the regular case this is part of the "type (i,k)" statement. Here it is an additional hypothesis; the positive gaps found numerically on the rays are consistent with it.
**Lemma (gap on the rays).** Assume (C4'') in the liquid region near a ray x_i = x_j = min, and that c(x) is not taken at another critical point. Then there are a contour from q_j to q_i round {p_i,q_k,p_j} on which F_x >= zeta* > c(x), and a contour round q_k on which F_x <= c(x).
 *Proof.* On the ray, by continuity, the components of p_i and p_j merge at c(x), and up to this level neither contains another p or c_0. Exactly one merger takes place at c(x). So just above c(x) the merged component contains p_i, p_j and no other p, and not c_0, until the next critical value zeta* > c(x). Its outer boundary at a level between is the first contour; the second is (C4') for q_k. QED
 (The first version of this proof assumed only (C4') and used the extra statement silently.)
 So the exponential gap on the rays needs no computation once (C4'') is known. Numerically zeta*-c > 0 at all 33 ray points where the saddle was resolved, from .006 to .3, small near the centre (levels2.out).
**Still open in step 2:** a proof of (C4''); the residue (local) terms with these contours, as in "Sharp error bound", item 3; the size of the entries between different rays.
