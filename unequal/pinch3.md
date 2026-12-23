# Threshold law without expansion. Registered before running pinch4.py on the shapes listed under "Test"
 G(u) = R(u+1)/R(u) = +-prod_k (Eh(q_k,u)/Eh(p_k,u))^{2 a_k}  (|G| = e^{-2F}),  gamma = closed vertical loop Re u = th.
 **W_j = (1/j!) int_{gamma^j} prod_i G(u_i) du_i/(2 pi i) prod_{i != k} Eh(u_i-u_k) / prod_{i,k} Eh(u_i-u_k-1)**   (up to sign^j),
 P(K_1 = m, K_2 = m+j) ~ W_j exp(-s(m+j/2+z)^2),  z = t - l2/2, s = 2 pi/tau, plus the two independent local gas fields.
 The integrand is elliptic in every u_i, so W_j does not change when gamma moves inside its cell. The Gaussian approximation at th gives weight(j) of pinch2.md.

## Derivation (sketch, not a proof)
 1. The error of the one-gas inverse is E = int int e^{F(eta)-F(zeta)} S(zeta,eta) f_eta(w) g_zeta(b), S = Th_l(z+(eta-zeta)/2)/(Th_l(z) Eh(zeta,eta)). Its critical part has zeta on the loop through th, eta on the loop through th+1; it is of size e^{-2F(th)} and stops being small at the threshold.
 2. In det(1+E) the functions meet in sums over faces of a cut: sum_w f_eta(w) g_zeta(w). By Fay's identity in the form of Theorem H, step 6, this sum telescopes to H_f - H_f'. The functions f, g live on E = C/(Z+i tau Z) up to R, so H has a simple pole at eta = zeta mod 1, that is at eta = zeta+1.
 3. The cut through the neck goes on on both sides. On one side the sum converges for eta-1 to the left of zeta, on the other side for eta-1 to the right. The two telescoped pieces cancel except for the residue: the sum is a delta function at eta = zeta+1. **This is the tie of pinch2.md.**
 4. So the determinant becomes det(1+S) on L^2(gamma), S(u,u') = Th_l(z+(u'+1-u)/2)/(Th_l(z) Eh(u,u'+1)) G(u') du'/(2 pi i). By Fay's determinant identity the j-th term of the Fredholm expansion is W_j Th_l(z+j/2)/Th_l(z). QED (sketch)
 To be proved: that the ends of the cut (the terms H at the two far ends) and the other parts of E are exponentially small; the twist for two heights instead of one.
## Checks before the test
 pinch3.py: W_j from the coefficients of det(1+lam S): independent of the auxiliary z (.13, .41), of the mesh (160, 240) and of the position of gamma (moved by .02), all to the digits printed for j <= 3.
 pinch3_explore.out, 7 shapes already used (not a test): largest error .0010 .0023 .0035 .0072 .0039 .0004 .0025, where the expanded formula has .0010 .0045 .0212 .031 .0032 .0008 .0026. error*e^{gap} is between .058 and .133 (gap 2.9-5.6 at the two gas centres, g2pred.full), so what is left looks like the finite size of the two gas regions and not like powers of 1/N.
## Test
 tau=.3: (14,18,28) gap 6.88, (20,24,38) gap 9.68; tau=.35: (17,21,35) gap 6.21, (19,23,39) gap 6.82, (21,29,41) gap 9.29; tau=.4: (20,26,40) gap 6.36. In three of them j=2 has weight .23-.85 (before the theta factor). t = .05,.2,.4,.7.
 PASS: (i) total variation (max over t) < .3 e^{-gap} in every case; (ii) at least 5 times smaller than for the expanded formula and than for the two-gas law, in every case.

**Result (pinch4.out): PASS in all 6 cases, (i) and (ii).** Largest error over t:
 (14, 18, 28): 5.6e-05 (allowed 3.1e-04); expanded 2.0e-03 (x36), two-gas 1.6e-02 (x286)
 (17, 21, 35): 1.8e-04 (allowed 6.0e-04); expanded 2.0e-02 (x111), two-gas 5.0e-03 (x28)
 (21, 29, 41): 5.7e-06 (allowed 2.8e-05); expanded 1.2e-03 (x211), two-gas 1.5e-02 (x2632)
 (19, 23, 39): 4.0e-05 (allowed 3.3e-04); expanded 1.7e-02 (x425), two-gas 3.7e-03 (x92)
 (20, 24, 38): 1.7e-06 (allowed 1.9e-05); expanded 1.2e-03 (x706), two-gas 1.1e-02 (x6471)
 (20, 26, 40): 1.4e-04 (allowed 5.2e-04); expanded 1.2e-02 (x86), two-gas 3.1e-03 (x22)
**Status:** conjecture with a derivation sketch. The two points under "To be proved" are open. It covers one gas region, the threshold and small j beyond it in one formula; large j (deep in the two-gas region) is not tested.
**Update:** DRESSED.md proves (candidate) the corresponding statement for the inverse matrix without twist. The law itself is still open.
