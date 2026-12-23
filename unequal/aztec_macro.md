# Equation (100) for the Aztec diamond, d proportional to n
Model: square lattice Fock weights of genus 1 on C/(Z+i b Z), angles 0, 1/4, 1/2, 3/4, parameter t (value at the central face). t = 0, 1/4, 1/2, 3/4 are the four alignments of the two-periodic weights of Berggren-Nicoletti 4.6 (Remark 4.18), other t are other 4-periodic weights with the same curve. B = i b.
**Offset of the gas height, derivation.** In the gas, P(edge wb) = (1/2 pi i) * integral of K(w,b) beta_b(u) omega_w(u) over a vertical loop of length i b. By the degenerate Fay identity the integrand is d log(E(al_j,u)/E(al_i,u)) + [(log theta)'(t_f) - (log theta)'(t_f')] du, f, f' the faces of the edge.
 So E h(f) = (linear in f) + (b/2 pi)(log theta)'(t_f). With the trace formula of Theorem H, steps 6-7 (it gives -<k>-z), the gas height at a single face is k + c_f, c_f = t + (b/2 pi)(log theta)'(t_f), k = integer label with weight exp(-(pi/b)(k+t)^2) (hexagon: b -> tau, 2 pi/tau for pi/b because of the double cover).
 Checked for the hexagon, single face (numbers of bn45.md): .0059447, .0128480, .0218522, .0389066 (with the mean of k). Average over the classes of faces: hexagon t+r/3 with theta_3: formula of macro.md. Aztec diamond t+r/4 with theta_4:
   **c = t - s(t), s(t) = - b sum_m sin(8 pi m t)/sinh(4 pi m b).**  s = 0 at all four alignments.
**Prediction.** d = average height of the gas region (in units of 4 Thurston steps) minus its limit shape value:
   log Z_{n,d} = A_n - (pi/b)(d+s(t))^2,  d in Z + eps_n + t - s(t),  eps_n = 0 for n = 1, 2 mod 4, 1/2 for n = 0, 3 mod 4,
 exactly for |d|/n below a constant. For the two-periodic weights: **log Z = A_n - (pi/b) d^2, d in Z + r/4: F_1 = 0, F_2 exactly quadratic.**
Found or fixed from pilot runs: eps_n and the orientation (b=.5, .7), the sign of s (b=.4, t=.07: I had first copied the formula of the hexagon, theta_3 instead of theta_4).
**Test, registered before the run** (aztec_macro2.py, R/n=.2): b=.3: t=.11, .25; b=.4: t=.2; b=.5: t=.07, .3; n = 30, 45, 60 and 71 (classes 2, 1, 0, 3). l = (2 pi/b)d*, d*/n = +-.01, .02, .03.
Pass, each series: determinants positive; error of the mean < 1e-4 at n=71 and < 1/10 of the change produced by shift +.001 or that by scale x1.01, whichever is larger; odd part of the remainder at d*/n=.02 below .02 at n=71; |even part| at .02 below .1 for all n (a missing N^2 (d/N)^4 term or a wrong scale by 1% would give (pi/b) .01 d*^2, about .2 at b=.3, n=71).
## Result (aztec_macro2.out): 5 of 5 series pass
* b=.3: error of the mean at n=71 1e-8 and 1e-9; b=.4: 2e-7; b=.5: 6.5e-5 and 7.3e-5. The series b=.5, t=.3 passes only just (7.3e-5 against a limit of about 7.7e-5).
* b=.3 and .4: remainder even and quadratic in d*, .020, .038, .028 at d*/n=.02: noise of the average.
* b=.5: the remainder is not yet regular; at d*/n=.03, n=71 it is -.12 (t=.07). Either finite size effects (they decay slowly at this b) or the end of the range where the law is exact. Not decided. So for b=.5 the claim is tested only up to d/n=.02.
* Largest height tested: d = 2.1 (n=71).
**Status.** For d fixed: discrete Gaussian of Berggren-Nicoletti (proved by them, centred moments), offset c derived above. For d proportional to n: numerical, no proof.
**Later:** the irregular remainder at b=.5 is explained (the averaging box left the gas region above d/n=.0225), see QUADRATIC.md; with a smaller box the law holds up to d/n=.04. The quadratic form of F_2 is proved there (candidate).
