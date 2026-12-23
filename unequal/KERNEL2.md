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
