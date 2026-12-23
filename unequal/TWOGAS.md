# Beyond the threshold: two gas regions with correlated discrete Gaussians (numerical, nothing proved)
Sides (N,N,2N), one-angle class. Threshold kappa-2 (PROOF.md, Theorem Y) is .60 at tau=.3, below 1 for every tau: these hexagons are beyond it.
**1. Two gas regions.** Exact edge probabilities along the long axis (twogas30.out, and the runs of hexdd.py with N <= 48): liquid at the centre (deviation from the gas pattern .05-.3), gas near both ends, at about (-+1.1N, +-1.1N, 0) (deviation 1e-5 at tau=.3, N=18). For (12,12,16), below the threshold, one gas region at the centre.
**2. Joint law.** h1, h2 = heights at the two gas centres. E e^{i(x1 h1+x2 h2)} = C(ix1) C(ix2) sum_k G(k) e^{ik.x}, C = gas constant of the regular hexagon (same t), and
     G(k) ~ exp(-(1/2)(k+z)^T Q (k+z)),   Q = [[a,b],[b,a]] independent of t and N,   z = z_N + t(1,1).
 Joint fit over all t and N (twogas_explore.out; weights > .01):
   tau=.65, N=42...50: 65 data, 13 parameters: rms .013 in log G, max .027; without correlation (b=0) rms .26. a=10.63, b=-.99.
   tau=.5,  N=32...42: 62 data, 15 parameters: rms .008, max .018; without correlation rms .34. a=13.83, b=-1.28.
**3. Sum rule.** a+b = 2 pi/tau: 9.635 / 9.666 (tau=.65), 12.559 / 12.566 (tau=.5). Reason (heuristic): t enters through the base curve and moves z along (1,1); if the regions merge, k1=k2, the law must become exp(-(2 pi/tau)(k+z)^2). One new number remains, a-b = 11.6 and 15.1: it must come from the genus 2 curve (double cover of the base curve with one pair of branch points).
**4. Shift.** z1+z2 = 0 mod 1 at t=0 (symmetry), z1-z2 grows linearly in N: .175 per unit of N (tau=.65), .155 (tau=.5). Not derived.
**Conjecture.** For a hexagon beyond the threshold (one branch point) the gas heights are a two-dimensional discrete Gaussian as above, plus independent gas noise; Q is given by the period matrix of the genus 2 double cover, with Q(1,1)^T = (2 pi/tau)(1,1)^T.
## Status of the evidence: registered tests
* twogas_test.md: undecided (tau=.3, four values of k only).
* twogas_test2.md: failed as run, technical (solver accuracy, zero of C at t=.5).
* twogas_test3.md: not met at m=N; a label error was found.
* twogas_test4.md: predictions fixed before the run. (C) a+b = 2 pi/tau within 2%: PASS at both tau (1.6%, .8%). (B) Q11=Q22 within 3%: pass at .65, 3.5% at .5, i.e. FAIL. (A) misfit: FAIL at both (rms .073 and .38 against .05). (D) control 3 times worse: pass at .65 (3.8), FAIL at .5. At tau=.5 the larger N were beyond the accuracy of the solver (weights down to -.8).
* The numbers in item 2 are from an EXPLORATORY run made afterwards: only sizes where two elimination orders agree to 1e-8, and the face chosen by the least negative deconvolved weight. They are good, but not a blind confirmation.
## Warnings
Double precision fails for these hexagons above N about 30, double-double (banddd.c) above N about 60 (tau=.65) or 45 (tau=.5). Outputs of sparse2.py and of hexdd.py/twogas_joint2.py at larger N are invalid.

# The formula (derived heuristically, tested blind; not proved)
Centred hexagon with half-widths a=(a_1,a_2,a_3) (sides l_1=a_2+a_3-a_1, ...), beyond the threshold of Theorem Y. E = C/(Z+i tau Z), al = (1/6,1/2,5/6).
**Curve.** Double cover S of E branched at c_0 and conj(c_0), 0 < Im c_0 < tau/2, on which the inner oval has two lifts O_1,O_2 and the outer oval one. Genus 2.
**Differential.** omega = h du, odd under the deck map, simple poles over al_k with residues +-a_k alternating along the outer oval, no real periods:
   h = C sqrt(th1(u-c_0) th1(u-conj c_0)) th4(u-D-e) th4(u-D+e) / prod_k th1(u-al_k),   D = (sum al - Re c_0)/2.
 So omega vanishes at the branch points. This is needed for u -> x(u) (the solution of omega + sum x_k dlog|E(al_k,.)| = 0) to stay bounded there. Unknowns Re c_0, Im c_0, e, C; equations: three residues and int_{O_1} omega = 0. One solution was found in every case tried (12 random starts).
**Law.** eta = th1(u-Re c_0)/sqrt(th1(u-c_0) th1(u-conj c_0)) du, V = path from the outer oval up to O_1 and back by conjugation:
   Q11+Q12 = 2 pi/tau,   Q11-Q12 = 2 pi |int_{O_1} eta / int_V eta|,   H = (1/2 pi i) int_V omega,
   (h_1,h_2) = (Y_1,Y_2) + (K_1,K_2),  P(K=k) ~ exp(-(1/2)(k+z)^T Q (k+z)),  z = (NH+t, -NH+t),  Y_1,Y_2 independent gas noises.
 Q = -2 pi i B, B the matrix of the O-periods of the holomorphic differentials normalised on V_1,V_2. The sum rule is the pull-back of du/(i tau).
**Comparison with the earlier fit** (sides (1,1,2), nothing adjusted), theory/fit: tau=.65: Q11 10.669/10.625, Q12 -1.002/-.990, step of z1-z2 for N->N+2 .3513/.35; tau=.5: 13.838/13.834, -1.272/-1.276, .3082/.308. Gas centres x* 1.154, 1.192; found by trial at 1.13-1.14.
**Blind test** (blind2.md registered in commit 4a2cb52, blind2.out): full joint law of the two heights against exact determinants, only an integer translation free, max over t=.05,.2,.4,.7 of the total variation distance:
   sides (16,24,40), tau=.4: .0018;  (12,24,36), tau=.4: .0020;  (32,32,56), tau=.5: .0010. Falling with N in all three. With Q12=0: .022, .090, .158; with H=0: .29, .22, .53. ALL CRITERIA PASSED.
**What a proof needs.** The approximate inverse on S: kernel with the genus 2 theta function, junctions through a liquid centre, contours through the branch cut. Not started. Uniqueness and existence of c_0 are also not proved.  [Update: existence and uniqueness of c_0 are proved in BRANCH.md, Theorem Z.]
**General conjecture suggested by this.** For a polygon with one-angle weights and g gas regions the gas heights are a g-dimensional discrete Gaussian (period matrix of the double cover, mean N times the imaginary periods of omega) plus independent gas noise.
