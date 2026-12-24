# The law of the gas heights through domino shuffling (Theorem LL, conditional)
Read only inside the project. The aim: all orders of (100) at once, including F_1.
**Setting.** Aztec diamond with doubly periodic weights, genus g. For a size n and weights w let w_{n-1}, w_{n-2}, ... be the weights produced by urban renewal; they are again periodic, on the same spectral curve. Shuffling is a Markov chain that turns a sample of size m-1 with weights w_{m-1} into a sample of size m with weights w_m.
 **Fact.** One step changes the heights only at the active faces (half of all faces, those on which the renewal is done); at the others the height is unchanged, with the convention that the boundary heights are extended. At an active face the height is then drawn from the local conditional law.
**Label.** Fix disjoint windows W_i of size eps n in the gas regions. Outside a bad event B_m the heights in W_i at level m have one label k_i: a cluster of the gas pattern with intercept k_i that contains all but clusters of diameter < eps m/4. On the complement of B_{m-1} and B_m the label at level m is the label at level m-1, because the unchanged faces see it.
 P_m(k) = probability of the label k in Z^g at level m; r_m(k) = P_m(k)/P_m(0).
**(G) and part (a) are now treated in LABEL.md (candidate proof; torsion weights, or with local uniformity of Theorem 1.2 for all weights).**
**Hypothesis (G).** P_m(B_m) <= e^{-c m}, uniformly over the weights in the chain.
**(H) for the two-periodic weights: TILT.md (candidate proof).**
**Hypothesis (H).** For |k| <= delta_0 m: P_m(B_m, label nearly k) <= e^{-c m} P_m(k), i.e. a tear through the window is exponentially unlikely also when the label is atypical.

**Theorem LL.** Let e(n,w) be the shift of Berggren-Nicoletti, Q=(Im B)^{-1}.
 (a) Under (G) there is c' > 0 with
   P_n(k)/P_n(0) = exp(-pi (k-e).Q(k-e) + pi e.Q e) (1 + O(e^{-c' n}))  for |k| <= c' sqrt(n).
 (b) Under (H) the same for all |k| <= delta_1 n, some delta_1 > 0.
*Proof.* One step: |P_m(k)-P_{m-1}(k)| <= P(B_{m-1})+P(B_m), resp. the parts of these events near k. In (a) P_m(k) >= e^{-C k^2} by induction, so the relative change is <= e^{-c m + C k^2} <= e^{-c m/2} for |k| <= c' sqrt m. In (b) it is <= 2e^{-c m} (P_m(k')+P_m(k))/P_m(k) with |k'-k| <= 1, and the ratio of neighbouring masses is at most e^{C delta m} with C delta < c/2.
 Hence r_m(k) = r_{m-1}(k)(1+O(e^{-c m/2})), and for N > n, if the weights at level n of the chain from N are w: r_n(k) = r_N(k) (1+O(e^{-c n/2})).
 Given w at size n, for every N there are weights w^{(N)} at size N whose chain passes through w (urban renewal is invertible on positive weights). Let N -> infinity along a sequence where the shift e(N,w^{(N)}) converges. By Theorem 1.2 of Berggren-Nicoletti (centred moments; the law is determined by them) r_N(k) converges to the discrete Gaussian ratio for fixed k; here the limit is taken with n and k fixed, so no uniformity in k is needed. This gives the formula, with e = the limit. QED
**Consequences.** Under (b): in (100) F_2 is exactly quadratic, F_1 exactly linear, and *all* further terms in powers of 1/n vanish. Under (a) this holds for |delta| up to order sqrt(n). The reason is that the law of the label hardly depends on n.
 Independently of (H), F_2 is quadratic by Theorems JJ, KK.

**What is assumed.** (G) and (H) are not proved here. (G): decay of the inverse Kasteleyn matrix in the gas regions (Berggren-Borodin) makes it plausible; decay of correlations alone does not immediately bound the probability of a long contour. The uniformity over the chain is a compactness statement (bounded weights on a compact torus of divisors).
 (H) is the real point: the analogue, at the exponential order n, of the strict inequality of Theorem KK.
 Also needed: Theorem 1.2 for the weights w^{(N)}, uniformly enough to pass to a subsequence; true if the convergence is locally uniform in the divisor. Not checked in their paper.
**Numbers (SHUFFLE_reg.md).** First test unsuitable (one face reaches k by local bumps). Second test, same window and tilt at sizes n and n+4 (shuffle_law2.out): **failed as registered.**
 | b | delta*n (label) at n=52 | change of log E e^{l h} from n=52 to 56, t=.1 / .3 |
 |---|---|---|
 | .3 | .5, 1.0, 1.6 | 6e-9 / 1e-8, 1.6e-7 / 3e-8, 1.0e-6 / 1.9e-6 |
 | .4 | .5, 1.0, 1.6 | 4e-5 / 8e-5, 4e-4 / 2e-4, 1.8e-3 / 3.1e-3 |
 b=.3: decrease from n=20 by factors 370 to 20000; one of six values misses the factor 5 between n=28 and 52 (4.4). b=.4, delta=.03: no clear decrease between n=28 and 52. Labels here are at most 2.6, so the test does not separate (a) from (b) well.
 Compatible with (H) at b=.3, undecided at b=.4. Possible reason: with R=n/5 and b=.4 the box is close to the edge of the gas region (delta_g=.055 at rest size .2); not checked.
