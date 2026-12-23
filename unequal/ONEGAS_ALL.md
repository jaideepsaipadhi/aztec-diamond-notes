# One gas region, all shapes (including three different sides), up to the threshold
Conditional theorem: everything is reduced to one inequality (W) about critical values, which is tested but not proved. Read only inside the project.
F(u) = sum a_k log|Eh(p_k,u)/Eh(q_k,u)| for the centred hexagon with half-widths a, F(u+1) = -F(u). O = inner oval of the double cover (length 2). F_x = F + x.l, l_k = log|E(al_k,.)| has period 1.
**(S)** F has six sign changes on O (its three local maxima are positive). This is the condition of the conjecture in PROOF.md. The threshold is where the lowest maximum reaches 0.

**Lemma 12.** Under (S), for *every* x, F_x has at least four critical points on O.
*Proof.* F_x(u)-F_x(u+1) = 2F(u), whatever x is. Suppose F_x had only one maximum and one minimum on O. Then {F_x >= c} is an arc whose length decreases strictly from 2 to 0 as c grows; F_x(u) = F_x(u+1) means that a level arc has length exactly 1, and this happens for one c. So F would have exactly two sign changes. QED
**Corollary 13 (structure of the levels).** x in the open hexagon. dF_x has 6 poles and hence 6 zeros on the double cover (a torus). At least 4 are on O, so the remaining two are: a pair c, conj c in the interior (liquid), a pair on one arc of the outer oval (frozen), or a pair on O (gas). In the liquid case let M be the lower maximum and m the higher minimum on O. The three p's merge at the levels c(x) and M(x), the q's at c(x) and m(x), and m(x) < M(x) always.
*Proof.* As Prop. 3 of THEOREM_AA.md: three components, two mergers; the higher maximum on O only closes the oval. Two maxima and two minima alternate, so every minimum is below both maxima. QED
 In particular there is one gas region and no branch point, for every shape with (S). This part is unconditional.

**What replaces c_0.** The proof of THEOREM_BB.md uses the levels c+-, lambda, the local kernels J, the master formula and the weight phi. Here the double cover has no branch point, the disc around x = 0 is not needed, and lambda(x) is replaced by M(x) for the p's and by m(x) for the q's. Both differ from c(x) in the cells where they are used, as in Lemma G of KERNEL2.md.
 The new point is phi in the gas region. In BB each oval carried two maxima and two minima; here O carries three and three, and the pair that is created at the arctic curve is not the same pair everywhere. So (c+ + c-)/2 is not continuous. What is needed is only:
**(W)** There is a continuous phi on the closed gas region, phi = c on its boundary, near the boundary between the two new critical values, with phi(x')-phi(x) < d(x'-x), d(e) = max_O e.l, for neighbouring points of the interior.
 Necessary, and up to a smoothing also sufficient: c(y)-c(x) < d(y-x) for boundary points x, y whose chord lies in the gas region. (Along the boundary itself there is equality: dc = l(th).dx and l(th) is the support point.) Then phi = the mean of the largest and the smallest extension.
**Theorem FF (conditional).** Assume (S) and (W), 0 < tau, any half-widths. Then the conclusions of Theorem X hold: the height at a gas point is, up to an integer, a local gas field plus an independent discrete Gaussian with parameter z = -t+(1/2) sum(p_k-q_k)a_k, with error o(1).
*Proof.* THEOREM_BB.md, sections 1-6, with the changes above. To be checked line by line; the error is only o(1) because the liquid columns are treated as there.

**Numerical test of (W)** (chords inside the gas region; about 60000 random pairs of boundary points per shape, the 16000 largest values examined, 9 points on each chord)
 * onegas_random.out: random tau in [.2,1] and shapes. (S) true: 98 shapes, all satisfy the inequality; the closest, -1.2e-3, is at tau = .93, almost at the threshold. (S) false (still three maxima): 236 shapes, all violate it.
 * onegas_weight2.out: 12 chosen shapes, the same dichotomy. In the shape just past the threshold the worst pair is th = .853 -> 1.850: the two sides of the neck.
 * onegas_weight.out: the first version of the test used all chords and gave small positive values even for the regular hexagon. That was an error of the test: the gas region is not convex.
 So (W) seems to be equivalent to (S).
**Attempt to prove (W) from (S).** Suppose a chord violates it. Normalise f_s = F_{x_s}-c_s along the chord; f_s decreases in s at every point of O, so all critical values decrease. The pair (a,b) created at x has value 0 at s=0 and is negative at s=1; the pair (a',b') that dies at y has value 0 at s=1 and is positive before. So they are different pairs, a (a maximum) is below b' (a minimum), and the cyclic order must be B a b A b' a': one wiggle low, one wiggle high.
 Near the threshold this is exactly the neck (low side th, high side th+1). To exclude it under (S) one has to use the sign of F at the two wiggles. Not done.
**Consequence for the threshold.** Lemma 12 and Corollary 13 hold up to the threshold for all sides. Together with the dressed kernel this is the natural way to Theorems CC, DD for unequal sides, with level curves instead of vertical lines. Not done.
