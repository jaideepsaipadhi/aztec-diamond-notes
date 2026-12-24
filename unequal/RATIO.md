# The ratio method (plan of proof, 23 Dec 2026). Candidate, nothing checked outside the project.
Goal: P_N(k+1)/P_N(k) = exp(-(pi/b)[(k+1+t)^2-(k+t)^2]) (1+O(e^{-cN})) for |k| <= delta_0 N, without growth steps.
Hexagon: b -> tau/2 (scale 2 pi/tau). Aztec: any weights for which (A), (B) hold (no torsion needed).

## Setting
Two windows F (centre) and F* (distance about eps N, both deep in the facet). P^{(l)} = measure tilted by e^{l S_F}, l = lambda N, |lambda| <= lambda_0; smooth field (shuffling manuscript, Prop. tiltdecay). label_F, label_{F*} = nearest lattice points to S_F, S_{F*}. noise_F = S_F - label_F, a function of the edges in F only (given the residue class).
Good event Gd = {label_F = label_{F*}, both averages within 1/8 of the lattice}. Prop. integer for P^{(l)}: P^{(l)}(not Gd) <= e^{-cN}.

## Identity
P(k) = Z_l e^{-lk} E^{(l)}[e^{-l noise_F}; label_F = k]. Hence
  P(k+1)/P(k) = e^{-l} * P^{(l)}(label=k+1)/P^{(l)}(label=k) * M_{k+1}/M_k,   M_j = E^{(l)}[e^{-l noise_F} | label_F = j].
noise_F = O(1/N) on Gd (variance bound), so e^{-l noise_F} = O(1): all factors are harmless in size.

## (B) M_{k+1}/M_k = 1 + O(e^{-cN}) for k within O(1) of the tilted centre
Reduction: on Gd, label_F = label_{F*}. So up to e^{-cN} (relative, since P^{(l)}(label=k) is of order one near the centre) M_j = E^{(l)}[e^{-l noise_F} | label_{F*} = j]. It suffices that the edge configuration omega_F in F is independent of the pair (omega_{F*}, h(f*)), f* in F*, up to e^{-cN}:
  (B*) P^{(l)}(omega_F, omega_{F*}, h(f*) = j) = P^{(l)}(omega_F) P^{(l)}(omega_{F*}, h(f*) = j) (1+O(e^{-cN})).
Proof route for (B*): characteristic function in j = twist e^{i theta h(f*)} along a cut from f* to the boundary that avoids F. Twisted parametrix = untwisted + cut terms; near F the cut-end terms are (e^{i theta}-1) G(., f*-neighbourhood) = O(e^{-c dist(F,f*)}); cross entries between F and F* decay like e^{-c eps N}. Determinant factorization as in the disc argument of Prop. integer. Numerical check: condB.out (window edge probabilities change by 2.8e-5 at distance 6, factor 8.5 per unit of distance).
Missing: the twisted parametrix for the hexagon with the smooth field (exists for the Aztec diamond: shuffling manuscript Lemma parametrix + Prop. tiltdecay; for the hexagon: hexproof/PROOF.md Theorem H construction).

## (A) Local law of the tilted model
What exists: Theorem H (small cut twists, exponential error), Theorem L (all twists in a COMPACT set, by analytic Fredholm + convexity + three circles), Theorem M (field near the centre = independent discrete Gaussian L + gas field Y, limit law). None of these allows twists of order N: in Theorem H the cross terms at the end of the cut are (e^l-1) G, not small for large l.
Route: "Theorem H with a smeared big twist". The base tilt e^{l S_F} is, outside the window, gauge equivalent to Theorem H's cut twist with weight e^{l}; inside the window its curvature is spread over F (smooth field). So
 1. columns near the window: Q (full lattice, smooth field), decaying (shuffling manuscript, Prop. tiltdecay, hexagon version);
 2. columns away from the window: Theorem H's chart parametrix P_{l+l'} with total twist l+l' (l' small extra cut twist from f0 in F to the boundary); levels of step 3 lose e^{C_0 |l|}, harmless for |l| <= lambda_0 N with C_0 lambda_0 < gap;
 3. Steps 6-8 of Theorem H on the part of the cut outside the window: telescoping gives d_{l'} log T_{l+l'}(z) + const + integer + O(e^{-kappa N}), the constant coming from the window (local, depends on l only through the smooth field).
 4. With (B) the local constant is the independent noise, as in Theorem M. Hence the label law of P^{(l)} near its centre has ratios T-ratio with shift moved by bl/2pi, up to e^{-cN}.
Missing: a written proof of 1-3 for the hexagon, and a check that the relative errors are relative to T_{l+l'}(z), which is of size e^{b l^2/4pi} (Theorem H's errors are relative, so this should be fine).

## Conclusion
(A) x e^{-l} x (B): completing the square removes l exactly, giving the untilted ratio for every k with |k| <= delta_0 N (choose l = l(k)). Product over k, normalisation from |k| <= C (Theorems H/FF).

## Proof of (B*) from Lemma T (written 23 Dec, late; candidate)
**Lemma T (hexagon tilted kernel; to be proved as in the shuffling manuscript, Prop. tiltdecay, with Theorem H's charts).** Let A be the smooth window field of P^{(l)}, |l| <= lambda_0 N, and add a cut twist e^{i theta} from a face f* in the facet to the boundary. In the smooth gauge, for u, w within distance eps N of the centre,
  K^{-1}_{l,theta}(u,w) = Q(u,w) + (e^{i theta}-1) R_{f*}(u,w) + O(e^{-cN}),   |R_{f*}(u,w)| <= C e^{-c(|u-f*|+|w-f*|)}.
Here Q is the full-lattice kernel with the field A (no theta), and R_{f*} comes from the end of the cut (the axis rows next to f*, as in the error formula of Lemma parametrix).
Numerical support: hextilt2/3 (Q part), condB (R part decays with the distance, factor 8.5 per unit).

**Proof of (B*).** Let omega, omega* be edge configurations of F and F*, dist(F, F*) >= eps N, f* in F*. By inclusion-exclusion, as in Prop. integer,
  E^{(l)}[1_omega 1_omega* e^{i theta h(f*)}] / E^{(l)} e^{i theta h(f*)} = det(D + T_{l,theta}) on the edges of F u F*,
with T_{l,theta} = K K^{-1}_{l,theta} restricted to these edges. By Lemma T the F x F block is the theta-independent block of Q up to O(e^{-c dist(F,f*)}) + O(e^{-cN}); the F x F* and F* x F blocks are O(e^{-c eps N}). Since F has a bounded number of edges (fixed window) or, for the windows of size eps N, after the same block argument as in Prop. integer (finitely many local patterns per disc), the determinant factorizes:
  det(D+T) = det(D+T)_{F} det(D+T)_{F*} (1+O(e^{-c eps N})),  det(D+T)_F = P^{(l)}(omega)(1+O(e^{-cN})) independent of theta.
Fourier inversion in theta (h(f*) takes values in a translate of Z; the characteristic function is 2pi-periodic, and its denominator E^{(l)} e^{i theta h(f*)} cancels) gives (B*) with error O(e^{-c eps N}) relative to P^{(l)}(omega_{F*}, h(f*)=j) for j within O(1) of the tilted centre, where that probability is of order one. QED (given Lemma T).
Gap to watch: F is a window of size eps N in (B); the factorization must then be done for the joint law of the noise S_F - label, which is a function of all edges of F, not of a fixed finite set. Route: noise_F = sum of local terms; use the generating function E e^{s noise_F + i theta h(f*)} and the block argument for the weights K e^{s A'} (s A' is a tame field, shuffling manuscript Section 3), instead of single configurations.

## Proof of Lemma T (candidate; modelled on Prop. tiltdecay of the shuffling manuscript)
Notation of hexproof/PROOF.md, Theorem H: charts, the parametrix P_l (double contour formula with kernel S_l, eta round q_j for columns in chart j, zeta round p_i for rows in chart i), the three rays, the levels e(s) (max of F on the eta loops) and zeta(s) (min on the zeta loops) with zeta(s) - e(s) >= gap > 0 by (C1).
Let W subset W_1 subset ... subset W_4 be concentric boxes of side at most C eps N, consecutive distances >= eps N, centred at the window. The tilt e^{l S_F} with l = lambda N is, outside W, gauge equivalent to a cut twist e^{l} along a ray from the window to the boundary; add the cut twist e^{i theta} from f* along a ray that avoids W_4 except near f* (f* in the facet, possibly inside W_4: then the cut leaves W_4 radially). Inside W_4 write the weights as K e^{A}, A smooth, |A| <= C lambda/eps.
1. Q: inverse of the full-lattice matrix K e^{A~} (A~ = A on W_4, continued with the same bound, zero far out). Neumann series in a weighted norm: |Q(u,w)| <= C e^{-c|u-w|/2} if lambda_0/eps is small (the gas kernel decays, Theorem H step 4 / Lemma Gdecay).
2. P = P_{l + i theta}: Theorem H's chart parametrix with the total twist, in the smooth gauge outside W. By Theorem H step 3: K P - 1 = E^dbl + E^loc; |E^dbl| <= C e^{C_0 |l|} exp(N(e - zeta)) (the theta-function quotient costs at most e^{C_0 |l|}, |Re(eta-zeta)| bounded on the loops); E^loc lives on the rays, is O(e^{-c(|w|+|w'|)}) for rows and columns on different rays, and on the same ray is (e^{l}-1) or (e^{i theta}-1) times a gas single integral that decays with the distance to the END of the ray.
3. R(., w) = chi_4 Q(., w) for w in W_3, (1 - chi_1) P(., w) otherwise. The error K_l R - 1 lives on the rows next to the gradients of the cutoffs and on the rays outside W_1. The block with rows AND columns in this set is O(e^{-c_1 N}) for C_0 lambda_0 < gap/2 and eps small: single integrals connect points at distance >= eps N, double integrals carry e^{N(e - zeta + C_0 lambda_0)}, and on the l-ray the end of the ray is inside W, where R uses Q, not P. The theta-ray ends at f*: its end terms are (e^{i theta}-1) times gas integrals decaying with the distance to f*: this is the term R_{f*}.
4. As in Prop. tiltdecay: K^{-1} = R - R_{.S}(1 + E_SS)^{-1} E_{S.}, which gives Lemma T, with R_{f*} the contribution of the rows next to f*.
Points a referee should check: (i) that the gauge between the smooth field and the l-cut costs at most e^{C |l|} in every entry used (as in the Aztec case); (ii) that Theorem H's chart assignment works when the l-ray and the theta-ray are different rays (it is stated for one cut; both twists are of the same kind, so the charts can be centred as in Theorem H step 4, a different centre for each column); (iii) the level estimate with the extra factor e^{C_0 |l|} uses straight loops; Theorem H needs tau <= 1 for them.

## Proof of (A) from Lemma T (candidate)
Fix the base tilt l = lambda N (smooth window field) and add a real cut twist l' from the centre face f0 to the boundary along the straight ray (m,-m,0), |l'| <= l0 small. Write f(l') = log E^{(l)} e^{l'(h(f0)-N/2)}.
1. (Trace.) f'(l') = sum over the cut edges e = (w,b) of K(e) K^{-1}_{l,l'}(b,w), up to the sign of the orientation.
2. (Near part.) For cut edges inside W_3, Lemma T (with theta replaced by the real twist l', which changes nothing in its proof since |l'| is small) gives K^{-1} = Q_{l'} + O(e^{-cN}), where Q_{l'} is the full-lattice kernel with field A and the small cut twist: a local quantity, call its contribution a_N(l, l'). It depends on N only through the field A (that is the O(1/N) drift, which does not matter here, see below).
3. (Far part.) For cut edges outside W_3, K^{-1} = P_{l+l'} + O(e^{-cN}) (chart parametrix with total twist). Theorem H, steps 6-7, applies verbatim to the sum over these edges: Fay's identity telescopes it; the single integrals give an integer, the boundary term vanishes, and the double integral reduces to the residue of a double pole on one vertical loop:
     d_{l'} log T_{l+l'}(z) + const + b(l, l') + O(e^{-cN}),
   where b(l,l') is the boundary term at the inner end of the far part (the face where the cut enters W_3), again local.
4. (Remaining correction) as in Theorem H step 8: the correction terms see the finite size only through E^dbl, which is O(e^{-cN}) by the level estimates of Lemma T.
5. Integrating from 0 to l': f(l') = log T_{l+l'}(z) - log T_l(z) + c(l, l') + integer * l' + O(e^{-cN}), with c(l,l') = local (a_N + b integrated). This is exactly the statement tested in hexA.out (c agrees between N and 3N/2 with the same field to 1.7e-10).
6. (From h(f0) to the label.) h(f0) = label + Y(f0) with Y(f0) local. By (B) (independence of the local configuration near f0 and the label), E^{(l)} e^{l' h(f0)} = E^{(l)} e^{l' label} * E^{(l)} e^{l' Y(f0)} (1+O(e^{-cN})), as in Theorem M. So log E^{(l)} e^{l' label} = log T_{l+l'}(z) - log T_l(z) + (local, label-free) + O(e^{-cN}). The local part is the generating function of a quantity that does not depend on the label; comparing Fourier coefficients in l' on |l'| = l0 (Theorem L style: analyticity in l', normal family) gives P^{(l)}(label = k+1)/P^{(l)}(label = k) = [T-ratio with the shift moved by bl/2pi] (1+O(e^{-cN})) for k within O(1) of the tilted centre. This is (A).
Why the O(1/N) drift does not enter: we never integrate in the BASE tilt l; for each k we use one fixed l = l(k), and only the small l' varies. The local terms a_N, b depend on N, but they are label-free and cancel in the ratio.
Points to check: step 6 needs (B) for the configuration near f0 (fixed finite set), which is the easy case of (B*), not the window-size case; Fourier inversion in l' on a small circle needs the label law to have its mass near the tilted centre, true by Prop. integer for P^{(l)}.

## Remark: the window-size step of (B) is not needed
The ratio identity can be run with the label read from the window but the TILT of step 6 done by h(f0) only: in the ratio P(k+1)/P(k) = e^{-l} P^{(l)}(k+1)/P^{(l)}(k) M_{k+1}/M_k, the factors M_j = E^{(l)}[e^{-l noise_F} | label = j] involve the window noise. Alternative: tilt the base measure by e^{l S_F} as before, but compute P^{(l)}(label=k) only through the label (step 6), and get P(k) from P^{(l)}(label = k) = e^{lk} E[e^{l noise_F}; label = k]/Z_l. The window noise still enters. So the window-size case of (B) IS needed, unless the noise factor is shown to be label-free directly: E[e^{l noise_F} | label = j] independent of j. Status: open (route in the proof of (B*)).

## Way out: the generating-function form needs no window-size (B)  (23 Dec, 23:00)
Statement (Theorem GF, candidate). For |l| <= lambda_0 N,
   log E e^{l (S_F - off)} = log [T_l(z)/T_0(z)] + A_N(l) + O(N e^{-cN}),
where A_N(l) = integral_0^l a_N, and a_N(l) is computed from the FULL-LATTICE model with the smooth field (Q_N of Lemma T) and the gas data near the window only. A_N is label-free by construction. CORRECTION after a hostile read (23:03): A_N is not O(1). Its derivative a_N(l) contains E^{(l)}[S_F - h(f0)], whose value at l = 0 is the gas offset (the mean of the window average relative to the label, c(t) in Conjecture 7.1 up to an integer), a constant of order one; integrated up to l it gives l c. Write A_N(l) = l c_N + B_N(l). Then c_N = c(t) + O(e^{-cN}) (gas kernel at l = 0), and a_N(l) - a_N(0) = O(|l|/N^2) by Lemma 'means' (the response of local means to the field is O(1/N) over the whole range |l| <= lambda_0 N), so B_N(l) = O(l^2/N^2) = O(1).
Proof: d/dl log E e^{l S_F} = E^{(l)} S_F = E^{(l)} h(f0) + E^{(l)}[S_F - h(f0)].
 - E^{(l)}[S_F - h(f0)]: a linear combination of edge probabilities near the window; by Lemma T equal to the same quantity for Q_N, up to e^{-cN}: local, label-free.
 - E^{(l)} h(f0): steps 1-5 of the proof of (A) with l' -> 0 (trace along the cut, near part local from Q_N, far part telescoped): d_l log T_l(z) + local + integer + O(e^{-cN}).
 Integrate in l from 0. The earlier "obstacle" (12.156) treated the integral of the local term as an error; it is not an error but the local factor A_N, which we do not need to compute.
Consequence for (100): the Legendre transform of log E e^{l S_F} at l = lambda N has N^2 F_2 + N F_1 coming ONLY from log T_l(z) + l c(t) (B_N = O(1)), so with heights measured by the window average, F_2 is exactly quadratic, F_1 exactly linear with constant given by t (e_0 = -t), and the remaining terms are O(1) and explicit-local. This is Conjecture 7.1 at the level of (100), which is what Professor Nicoletti asked for; the pointwise statement P(k) = DG(k)(1+O(e^{-cN})) additionally needs window-size (B).
Numerical support: hexfix/hexfix2 (R_N = A_N converges exponentially in N for fixed l), hexA (local term agrees between N and 3N/2).

## Hostile read, point (ii) of Lemma T (two cuts)
Theorem GF does not need the theta-cut at all: it uses Lemma T with theta = 0 (one cut, the ray along which the window tilt is gauge equivalent to Theorem H's twist e^{l}), and E^{(l)} h(f0) is the sum of edge probabilities along that SAME ray, which is exactly the sum that Theorem H, step 6, telescopes. So the two-cut issue concerns only (B), i.e. only the pointwise law P(k), not the (100) statement. For GF the remaining points to check are (i) the gauge cost e^{C|l|} and (iii) straight loops (tau <= 1).

## Hostile read, point (i): gauge cost
The window tilt e^{l S_F} is a face field; write it as a gauge phi on faces. phi varies across F by at most l, and is Lipschitz with constant |l|/N = lambda per lattice step (F has side of order N). Hence a kernel entry K^{-1}(b,w) at distance d changes by a factor at most e^{lambda d}. Lemma T's errors decay like e^{-c d} (gap, Lemma Gdecay), so they survive with rate c - C lambda > 0 provided lambda_0 < c/C. This is the origin of the restriction |l| <= lambda_0 N, not an extra loss. Entries at distance O(1) (the near part of the trace) change only by e^{O(lambda)}, which is exactly the field dependence already in Q_N. Point (i): OK.
Point (iii): tau <= 1 is a hypothesis inherited from Theorem H; GF is stated under it.
Status: Theorem GF has a candidate proof with all three referee points addressed, resting on Lemma T (theta = 0) and the telescoping of (A).

## New route to the pointwise law without window-size (B)  (23:06)
Idea: never pass from S_F to the label. S_F = label + c(t) + noise, noise of size 1/N, so the law of S_F is a sum of narrow bumps at k + c(t), one per k. P(k) is the mass of bump k. Take g smooth, 1-periodic, g = 1 near 0 and 0 near 1/2. Then
   P(k) e^{l(k+c)} = E[e^{l S_F} g(S_F - c) ; bump k] up to noise tails,
and with the tilt l = lambda N the tilted law sits on O(1) bumps. Expand g = sum_m g_m e^{2 pi i m x}: only |m| <= M are needed for error N^{-K} (g smooth). So we need GF at COMPLEX twist z = l + 2 pi i m, |m| <= M.
Key point: e^{(l + 2 pi i m) S_F} is the same window functional with a complex coefficient. It is ONE cut with a complex twist, not a second theta-cut. Gauge cost: the imaginary part has |e^{i phi}| = 1, free. Telescoping: Theorem H steps 6-7 are analytic in the twist; T_z is entire in z by the identity T_l(v) = e^{b l^2/4pi} e^{-lv} T_0(v - b l/2pi). Use the ratio form (not log) to avoid zeros.
Claimed consequence (candidate): P(k) = DG(k) (1 + O(N^{-K})) for every K, with DG the discrete Gaussian of Conjecture 7.1. Weaker error than e^{-cN}, but the full pointwise law, and no window-size (B).
Needed: (a) Lemma T and (A) at complex twist (same proofs, check analyticity); (b) noise tails: P(|noise| > 1/4) small, from GF at real l of size N (Chebyshev/Chernoff on S_F - label, which GF controls through A_N local).
PREDICTION before any test: hexA-type check at z = l + 2 pi i, local term agrees between N and 3N/2 to ~1e-8 at N = 40.

## Check of the complex twist z = l + 2 pi i m  (23:08)
1. Theta side. T_0(v + i b) = e^{pi b - 2 pi i v} T_0(v) (shift k-sum; e^{-2 pi i k} = 1). So v -> v - b(l + 2 pi i m)/2pi = (v - bl/2pi) - i b m is a quasi-period shift and
   T_{l+2 pi i m}(v) = (explicit nonvanishing factor) * T_l(v).
   The zeros do not move: the parametrix of Theorem H at complex twist has the same charts and the same non-degeneracy as at real twist l. Step (a) for (A): OK.
2. Nonvanishing of det K_z (needed for Lemma T at complex twist; not a probability measure any more). E e^{z S_F} = sum_k P(k) e^{z(k+c)} E[e^{z noise} | k]. Since k is an integer, e^{2 pi i m (k+c)} = e^{2 pi i m c} is the same for all k, and E[e^{2 pi i m noise}|k] = 1 + O(m^2/N^2)·(tilt factor). So |E e^{z S_F}| = E e^{l S_F} (1 + O(M^2/N^2)) > 0. Lemma T's proof (parametrix + level estimates + gap) never uses positivity, only invertibility and the decay of the parametrix, which by 1. is that of real twist l. Lemma T at complex twist: OK, candidate.
3. Remark: point 1 is the exact counterpart of the integrality of the label: frequency 2 pi m only sees the phase e^{2 pi i m c}. This is a consistency check of c(t).
Remaining for the pointwise law: (b) noise tails. Candidate: Chernoff with GF at real l of order N gives P(|S_F - label - c| > 1/4) <= e^{-c' N}? Needs A_N(l) local bound for |l| ~ lambda_0 N applied to S_F - label - c, which is not one window functional. Open.

## Noise tails without a separate concentration step  (23:10)
Correction of scale: e^{z S_F} puts the coefficient z/|F| ~ z/N^2 on each face. For z = l + 2 pi i m with |l| <= lambda_0 N and |m| <= eps N^2 the per-face field is <= lambda_0/N + 2 pi eps: small. (The "O(1) fields" obstacle of 12.156 was for the label route, not this one.) The imaginary part has no gauge cost. So Lemma T and Lemma 'means' apply for |m| <= eps N^2, and
   B_N(l + 2 pi i m) - B_N(l) = integral_0^{2 pi m} O(s/N^2) ds = O(m^2/N^2).
The theta part is a theta series, i.e. an exact sum over integers k: sum_k DG(k) e^{z(k+c)}. So
   E e^{z S_F} = [sum_k DG(k) e^{z(k+c)}] * e^{B_N(z)} (1 + O(N e^{-cN})),
and e^{B_N(l+2 pi i m) - B_N(l)} = 1 + O(m^2/N^2) is the characteristic function of a bump of width O(1/N). Fourier inversion with g smooth (Gevrey, coefficients e^{-c sqrt|m|}), truncated at M = eps N:
   mass of S_F outside the bumps <= e^{-c sqrt N} (relative), and P(k) := mass of bump k = DG(k) (1 + O(e^{-c sqrt N})).
So (b) is not a separate step: the tails come from the same estimate. Candidate theorem (Pointwise GF): under (S), tau <= 1, the discrete component of the window height has law DG of Conjecture 7.1 up to relative error e^{-c sqrt N}. No window-size (B) is used.
Weak point for the hostile read: Lemma 'means' at complex twist with |m| up to eps N (O(s/N^2) bound on d a_N along the imaginary direction).

## Hostile read of the weak point: d a_N along the imaginary direction  (23:12)
d a_N/dz = Cov^{(z)}(S_F - h(f0), S_F) (complex "covariance": defined from the tilted kernel, no positivity needed), minus the part already in the theta side.
Naive count, edge by edge: S_F has weight 1/N^2 per face, h(f0) weight 1 per cut edge; the cut meets ~N edges near the window, giving N * (1/N^2) = 1/N, not 1/N^2. This would weaken the result to error e^{-c N^{1/4}}.
Resolution: write h(f0) - h(f) as the telescoped path sum; then Cov(h(f0), S_F) = (1/|F|) sum_f Cov(h(f0), h(f)). The part of Cov(h(f0), h(f)) shared through the label is exactly the theta-side term (it is what the theta series carries). The remainder is the covariance of local gas fluctuations, which decays like e^{-c|f - f0|} by Lemma T at complex twist (decay of the tilted kernel holds there by the quasi-period check). Summing: O(1)/N^2. The edge-by-edge count over-counts because the cut increments in the gas cancel in pairs (heights in a gas have bounded fluctuation).
So d a_N = O(1/N^2) along |Im z| <= eps N^2 holds, given Lemma T at complex twist. Weak point: OK, candidate.
Caveat recorded: this uses a clean split "label part = theta side, rest = local". That split is the content of Theorem GF at the level of the second derivative; it should be written out in full in the paper version.

## The split written out: facet rigidity  (23:14)
By construction a_N(z) = E^{(z)}[S_F - h(f0)] + (local constant) + O(e^{-cN}), the second bracket from the telescoping. Write
   E^{(z)}[S_F - h(f0)] = (1/|F|) sum_f E^{(z)}[h(f) - h(f0)],
and h(f) - h(f0) as a sum of edge indicators along a path in F. By Lemma T each edge term equals the full-lattice quantity p_e(zeta), zeta = z/|F| the face field on F, up to O(e^{-cN}).
Key fact (rigidity of the gaseous facet). In the full-lattice model with field zeta on F, the mean slope in the bulk of F is exactly 0 for |zeta| small, real or complex. Reason: the slope is the gradient of the free energy in the magnetic field; at a gaseous (slope 0) point the surface tension has a conical point, so its Legendre dual is affine with zero gradient on a neighbourhood of 0 in field space; the gas kernel is analytic in the field, so this persists for small complex fields.
Hence the path sum of p_e has no term proportional to the path length: E[h(f) - h(f0)] = phi(f), with phi(f) and d phi/d zeta bounded uniformly (contributions only near the endpoints and near the crossings of the boundary of F, each local by kernel decay). Therefore
   d a_N/dz = (1/|F|) sum_f O(1) * (1/|F|) = O(1/N^2),
for |Re z| <= lambda_0 N, |Im z| <= eps N^2. This is the split "label = theta side, rest = local" made exact: the label carries all non-local response because the facet's slope is rigid.
Status: Pointwise GF, candidate proof complete modulo Lemma T at complex twist (quasi-period check done).

## Hostile read of rigidity  (23:16)
1. Is the zero-slope set open in field space? Yes: slope (0,0) gaseous corresponds to a bounded complementary component of the amoeba (the compact oval), and the fields giving that slope form that open component. So the free energy is affine with zero gradient on an open set of real fields. OK.
2. Complex fields: the edge probabilities of the full-lattice model are analytic in the field (gas kernel, gap). Constant on a real open set implies constant on its complex neighbourhood. Need |zeta| = |z|/|F| inside that neighbourhood: |Im z| <= eps N^2 with eps below the distance to the amoeba boundary / 2 pi. OK, this fixes eps.
3. Field supported on F only: inside F at distance >> 1 from its boundary the model is the uniform-field model up to e^{-c dist}; a path from f0 to f in F crosses no boundary; terms near the boundary of F only enter through f within O(1) of it, total weight O(N)/N^2 * (1/N^2) after the d/dz, negligible. OK.
4. Possible improvement noted, not claimed: the complex range allows truncation at M = eps N^2, which with Gevrey g would give e^{-c N}; but then B_N(l+2 pi i m) - B_N(l) = O(m^2/N^2) is no longer small and the inversion needs its exact form. Keep the claimed error e^{-c sqrt N}.
Result: no flaw found. Pointwise GF stands as a candidate.

## Attempt: improve e^{-c sqrt N} to e^{-cN}  (23:18) -- FAILED, recorded
Idea: Chernoff on the noise with a real extra tilt s = lambda_0 N, using B(l+s) - B(l) - s a(l) = O(s^2/N^2) = O(1); this would give between-bump mass e^{-lambda_0 N/4 + O(1)}.
Failure: this reads E e^{z S_F} = Theta(z) e^{B(z)} as the Laplace transform of a convolution DG * nu with nu independent of k. That independence is window-size (B) again. Without it, a real tilt moves the discrete Gaussian and the noise together and the Chernoff bound does not separate them.
Third derivative route also fails: d^2 a_N = O(1/N^4) gives a cumulant remainder O(m^3/N^4), not small for m ~ eps N^2.
Conclusion: e^{-c sqrt N} is what the Fourier route gives; e^{-cN} is equivalent to window-size (B), which stays open. The pointwise law itself does not need it.
Numerical check at complex twist (prediction registered at 23:06) not run: the determinant code /tmp/mdet is real-only.

## Numerical check at complex twist (hexC.py, cdet.c in quad precision)  (23:25)
First run reported 1.0 everywhere: a bug (heights measured from N/2, the term z N/2 was not subtracted). Fixed as in hexA. Output (|exp(c_N - c_{3N/2}) - 1|, columns z = l, l + 2 pi i, l - 2 pi i, l = N/4):
N 12 7.01e-06 2.03e-05 2.03e-05
N 16 1.33e-06 2.71e-06 2.71e-06
N 20 2.08e-07 3.50e-07 3.50e-07
N 24 1.85e-08 2.89e-08 2.89e-08
PASS: decays exponentially (factor ~400 from N=12 to 24 in the real column, ~700 at complex twist); 2.9e-8 at N=24, already at the level predicted for N=40. Consistent with Lemma T and (A) at complex twist.

## Registered test beyond tau <= 1 (hexC_tau15.py, tau = 1.5)  (23:20) -- FAILED
Prediction (registered in the script before running): the local term stays local at tau = 1.5. Result: it does not, even at REAL twist. lam = .25: differences 7.6e-2 -> 2.7e-1 (growing) for N = 12..24; lam = .05: 5.6e-3 -> 1.5e-2 (growing, real), ~1e-1 (complex).
Cause not established. Since the real column also fails, the likely reason is not the complex twist but the geometry at tau = 1.5 with these parameters: either the window m = N/4 is not inside the gas region, or lam exceeds lambda_0 (the critical tilt shrinks with tau), or the tau <= 1 restriction of Theorem H is genuine. Not resolved; the theorems stay stated for tau <= 1.

## Diagnosis of the tau = 1.5 failure  (23:28) -- INCONCLUSIVE, test design
macro2 limits at tau = 1.5, t = .1: lam_c = .025, lam_r = .019 (eps = .1), lam_c -> 0 already at eps = .2. Compare tau = .5: lam_c = 6.0, lam_r = .46. So at tau = 1.5 the gas region is small (radius below N/5) and weak (tiny rigidity range).
 - First test (m = N/4, lam = .25): window outside the gas region, tilt far beyond lam_r. Invalid design.
 - hexC_tau15b (m = 2, l = 1): tilt beyond lam_r N ~ .2. Invalid.
 - hexC_tau15c (m = 2, l = .1, registered): real column flat at 6e-4 (no decay), complex ~1.4/N. The complex twist puts 2 pi/|F| ~ .3 per face on a 19-face window, far outside the tiny rigidity neighbourhood, so the complex column is not a test. The flat real column is not explained: window may still touch the gas boundary at N <= 24, or the correlation length is long.
Conclusion: these sizes cannot test tau > 1. Nothing is learned about whether tau <= 1 is genuine. A real test needs tau > 1 parameters with a large, strong gas region, or much larger N.

## Gas strength against tau (macro2 limits, eps = .1)  (23:30)
tau .5: lam_r .46 | tau 1.2: lam_r .048 | tau 1.5: lam_r .019 (t does not change these). The rigidity range, and with it the inverse correlation length of the gas, falls by about 10 between tau = .5 and 1.2. For tau > 1 the gas is intrinsically weak in this class: a valid test needs N >> 1/lam_r ~ 20 (tau 1.2) to 50 (tau 1.5), i.e. hexagon sizes 3N/2 of several hundred. Not attempted (run time). So the boundary tau <= 1 of the method sits where the gas starts to become weak; whether it is genuine stays open.

## tau = 1.2 at large N (hexC_tau12.py, registered 23:23, real twist, m = 3, l = .3)  -- PASS
N:  16 2.8e-3 | 24 2.4e-3 | 32 1.9e-3 | 40 1.6e-3 | 56 9.8e-4 | 72 6.1e-4 | 88 3.7e-4
log of the difference is linear in N from N = 40 on (ratio .61-.62 per 16 steps): exponential decay with rate ~ .03 per step, correlation length ~ 33, of the order 1/lam_r ~ 21 predicted by the weak gas. So the local term IS local at tau = 1.2: evidence that tau <= 1 is a technical restriction of the proof (straight loops), not of the result. Complex twist not tested at tau > 1 (the window would need |F| >> 2 pi / rigidity radius).

## Removing tau <= 1: bent loops for (C1)  (23:50, hexproof/c1bent.py)
Where tau <= 1 enters: Theorem H needs (C1) (zeta loops above eta loops) and (C2); PROOF.md proves both for tau <= 1 with STRAIGHT loops V_a, and (C1) fails for straight loops at tau = 1.6.
Idea: step 3 of Theorem H only uses a zeta loop homotopic to V_q and an eta loop homotopic to V_p in the torus minus the singular points. A loop inside the strip |Re u - a| < 1/3 around its own point a qualifies (the own point is a zero of the integrand, so which side the loop passes does not matter; the neighbouring singular points are outside the strip; crossings zeta = eta give the same N-independent residues as before). Best levels by a bottleneck (union-find with winding) on a grid.
Straight check (c1straight.py, reproduces PROOF.md): gap tau .8: .185; tau 1.6: +.004, +.004, -.006 at s = 0, .25, .5 (fails at s = .5, as stated).
Bent loops (60x60 and 120x120 grids agree to ~.05): gap > 0 at all s in {0,.125,...,.5}: tau .8: 3.3; 1.6: 2.6; 2.5: 2.2; 4.0: 1.6.
(C2) with its straight loop: +.12 (tau 1), +.036 (1.4), +.020 (1.6), +.006 (2), +.001 (2.5), ~0 (4).
Candidate conclusion: Theorem H, hence Lemma T, GF and the pointwise law, extend to tau <= 2 at least (where (C2) still has a visible margin), consistent with the tau = 1.2 test (hexC_tau12, passed).
SUSPICIOUS, must be checked before use: the bent gap (2.6) is an order of magnitude above the straight gap (.18) already at tau = .8. Either straight loops are simply far from optimal, or the strip condition is too permissive (e.g. the loops must also avoid a constraint I have not identified, such as the chart boundary between columns, or the relative position of zeta and eta loops). Not claimed until this is understood.

## CORRECTION (23:58): the bent gaps above were a BUG
The union-find winding test in c1bent.py gave false "wraps" (sign of the offsets), so the bottleneck levels were wrong. Found by checking F on the line v = tau/2 across the zeta strip at tau = .8: its maximum is .09, at x = q, so no zeta loop can have level above .09 and the gap cannot exceed ~.18. Replaced by a BFS with lifted v-index. Corrected bent gaps (100x100 grid), s = 0, .125, .25, .375, .5:
 tau .8:  .184 .196 .235 .320 .434
 tau 1.6: .0042 .0086 .0180 .0277 .0375   (straight: .0043 at s = 0, -.0057 at s = .5)
 tau 2.0: .0006 .0026 .0053 .0081 .0109
 tau 2.5: .0001 .0006 .0011 .0017 .0023
So: at s = 0 bent = straight = 2M (straight loops are optimal there); for s > 0 bent loops are strictly better and repair the straight failure at s = 1/2 for tau = 1.6. The gap stays positive at every tested s up to tau = 2.5 (minimum at s = 0, i.e. 2M), but becomes very small: margin 6e-4 at tau = 2.
Status: (C1) with bent loops holds numerically on this grid for tau <= 2.5; (C2) has margin .006 at tau = 2. Candidate: Theorem H (and Lemma T, GF, pointwise law) for tau <= 2, conditional on a proof of bent-loop (C1) for 0 < s <= 1/2 (only s = 0, = 2M, is covered by PROOF.md for all tau, if its proof of M > 0 is tau-free -- to check). Grid resolution must be pushed before anything is claimed at the small margins.

## M > 0 for every tau (closed form)  (00:05)
From ineq.py, M = Y at v = tau/2: M = pi/(6 tau) - log 2 - 2 sum_{k>=1} (-1)^k log(1 + r^k), r = e^{-2 pi/(3 tau)}.
Jacobi products with nome q = r: theta_2 = 2 q^{1/4} prod(1-q^{2n})(1+q^{2n})^2, theta_3 = prod(1-q^{2n})(1+q^{2n-1})^2. So
   prod_k (1+r^k)^{2(-1)^k} = theta_2 / (2 q^{1/4} theta_3),   and since -(1/4) log q = pi/(6 tau):
   M = log( theta_3(r) / theta_2(r) ).
Modular transformation (q = e^{i pi T}, T = 2i/(3 tau)): theta_3/theta_2 at q equals theta_3/theta_4 at q~ = e^{-3 pi tau/2}. Hence
   M = log( theta_3(q~) / theta_4(q~) ) > 0 for every tau > 0,  since theta_3 - theta_4 = 4 sum_k q~^{(2k+1)^2} > 0;  M = 4 q~ + O(q~^2).
Numerical check (mpmath): M(.5) = .3837, M(1) = .03594, M(2) = 3.228e-4, M(16) = 7.19e-33; log M / tau -> -3 pi/2. Agrees.
So the s = 0 end of (C1) (gap exactly 2M) holds for all tau, with gap ~ 8 e^{-3 pi tau/2}. This explains the tiny bent margins at tau = 2-2.5 (they are 2M). Remaining for tau > 1: bent-loop (C1) for 0 < s <= 1/2, and (C2) (straight margin also exponentially small).

## (C2) for every tau, up to one monotonicity step  (00:12)
(C2) reads min_v [2 Z(v) - X] > 0, Z(v) = log|E(0,1/2+iv)/E(0,1/6+iv)|, X = log|E(0,1/3+i tau/2)/E(0,i tau/2)|.
(ii) Value at v = tau/2. E(0,u) is theta_1(u) with nome q = e^{-pi tau} (Hx.E); the half-period shift gives |theta_1(a + i tau/2)| = const * theta_4(a). So
   2Z(tau/2) - X = log[ theta_4(1/2)^2 theta_4(0) / (theta_4(1/6)^2 theta_4(1/3)) ].
 Jacobi product theta_4(a) = prod(1-q^{2n})(1 - 2 x cos 2 pi a + x^2), x = q^{2n-1}. Factor by factor, using (1+x)(1-x+x^2) = 1+x^3 and (1-x)(1+x+x^2) = 1-x^3:
   g(x) = 6 log(1+x) + 3 log(1-x) - 2 log(1+x^3) - log(1-x^3),  g(x) = 3x + O(x^2).
 g > 0 on (0, x*), x* = .58069 (single root; checked). All x = q^{2n-1} <= q < x* iff tau > .1730. So the value at v = tau/2 is positive for tau > .173 (and PROOF.md covers tau <= 1): positive for every tau, ~ 3 e^{-pi tau}.
 Numerical check: closed form equals the direct minimum to all digits at tau = 1, 1.6, 2, 3 (1.2147e-1, 1.949e-2, 5.587e-3, 2.421e-4).
(i) The minimum over v is at v = tau/2: true numerically at tau = 1, 1.6, 2, 3 (argmin v/tau = .500). PROOF.md proves it only for tau <= 1 (series in r = e^{-2pi/(3tau)}). For tau > 1 the natural series is in q: the leading term 1/2 log[(cosh 2 pi v + 1)/(cosh 2 pi v - 1/2)] is decreasing in v on [0, tau/2], but the q-corrections are of the same order as the margin near v = tau/2. OPEN.
So for tau > 1: (C1) at s = 0 proved (2M), (C2) value proved; open: (C2) argmin, bent (C1) for 0 < s <= 1/2.

## (C2) argmin: reduction to one explicit inequality  (00:20)
Product formula: |theta_1(a + iv)|^2 is a product of factors 1 - 2y cos 2 pi a + y^2 over y in {e^{-2pi v} Q^n, n >= 0} and {e^{2 pi v} Q^n, n >= 1}, Q = e^{-2 pi tau}. With phi(y) = log[(1+y)^2/(1-y+y^2)] (the a = 1/2 over a = 1/6 factor ratio) one has phi(1/y) = phi(y), so the two families merge into one full geometric lattice:
   Z(v) = 1/2 sum_{n in Z} psi(t + n P),  psi(t) = phi(e^{-t}),  t = 2 pi v,  P = 2 pi tau.
psi is even, and psi'(t) = -rho(t) with the closed form rho(s) = 3 y (1-y)/(1+y^3), y = e^{-s} (from phi'(y) = 3(1-y)/(1+y^3)).
So Z is the P-periodization of an even function, and "min at v = tau/2" is equivalent to S'(t) <= 0 on (0, P/2), i.e.
   D(t) := rho(t) - sum_{n>=1} [rho(nP - t) - rho(nP + t)] >= 0   for 0 < t < P/2.
D vanishes at both ends (to first order at 0, by symmetry at P/2). Numerically, D(t)/(t(P/2 - t)) >= 2.1e-9 > 0 on a 20001-point grid for 51 values of tau in [1, 6] (29 terms of the sum). Not yet proved: crude bounds (|rho'| <= 9 e^{-s}) handle small t but not the balance near t = P/2, where D is second order with a coefficient ~ e^{-P/2}. A proof needs the second-order expansion at P/2 plus a bound in between.

## (C2) PROVED for every tau >= 1 (with PROOF.md: every tau > 0)  (00:32)
Need D(t) = rho(t) - sum_{n>=1}[rho(nP-t) - rho(nP+t)] > 0 on (0, P/2), P = 2 pi tau >= 2 pi, rho(s) = 3 r(y), r(y) = y(1-y)/(1+y^3), y = e^{-s}.
Facts about rho (elementary). r'(y) = p(y)/(1+y^3)^2, p(y) = 1 - 2y - 2y^3 + y^4. p' = 4y^3 - 6y^2 - 2 < 0 on [0,1], p(0) = 1, p(1) = -2: one root y0, s0 = -log y0 = .8314 < 1. Hence rho is decreasing on [s0, inf), and |rho'(s)| = 3 y |p(y)|/(1+y^3)^2 <= 6 e^{-s}.
Case 1, 1 <= t < P/2. D = sum_{j>=0} [rho(t + jP) - rho((j+1)P - t)] (regrouping, absolutely convergent). Both arguments are >= min(t, P/2) >= 1 > s0 and the first is smaller since t < P/2; rho decreasing there, so every term is > 0.
Case 2, 0 < t <= 1. Each bracket rho(nP-t) - rho(nP+t) <= 2t * 6 e^{t - nP}; summing, <= 12 e t e^{-P}/(1 - e^{-P}) <= .062 t (P >= 2 pi). And rho(t) >= (3/2) y(1-y) >= (3/(2e))(1 - e^{-t}) >= (3/(2e^2)) t = .203 t. So D >= .14 t > 0.
Hence Z(v) is minimal at v = tau/2, and with the value computed before (positive for tau > .173), (C2) holds for every tau >= 1. Together with PROOF.md: (C2) for every tau > 0.
Checks: the identity D = 3 sum_k a_k sinh(ku)/sinh(kP/2) (a_k from the y-expansion of rho) agrees with the direct sum to 1e-15 at three points; s0 and the bound |rho'| e^s <= 3.0002 (< 6) checked on a grid.
Remaining for tau > 1: bent-loop (C1) for 0 < s <= 1/2 (numerical only).

## Bent (C1): shifted straight loops suffice  (00:45, hexproof/c1shift.py)
Vertical loops Re u = a + delta, one delta per loop (|delta| < 1/3), reproduce the bent-loop gaps: tau 1.6: +.0043 .0083 .0161 .0260 .0372 (s = 0 ... .5), tau 2: +.00065 .0022 .0046 .0076 .0108. Optimal shifts: zeta loops delta = +-(.09 ... .16), eta loops +-(.18 ... .30) (the eta optimum reaches the edge of the strip at s = .5).
So (C1) for tau > 1 reduces to one-variable inequalities in v on fixed vertical lines, of the same type as (C2) (sums of log|theta_1|, i.e. periodizations), with explicit shifts.
Scale (straight loops, gap / e^{-pi tau}, s = 0, .05, ..., .5):
 tau 1.2: 1.215 ... 1.213 1.171 (all positive);  tau 1.6: positive up to s = .4;  tau 2: up to s = .2;  tau 2.5: up to s = .1;  tau 3: only s = 0.
At s = 0 the gap is 2M ~ 8 e^{-3 pi tau/2}, smaller than the e^{-pi tau} scale of s > 0. So a uniform proof must (a) use straight loops and concavity in s near s = 0 and (b) shifted loops beyond, with the switch point s1(tau) -> 0 as tau grows.
Plan for a proof on a finite range (say 1 <= tau <= 2): interval arithmetic as in ineq.py, with the explicit shifts; uniform in tau needs the asymptotic expansion in q = e^{-pi tau}. Not done.
Status of tau > 1: (C2) proved for all tau; (C1) proved at s = 0 for all tau; (C1) for s > 0: numerical (bent and shifted loops), proof plan above.

## (C1) on shifted lines: extrema only at v = 0 or v = tau/2  (00:20)
On the optimal shifted lines (zeta: a +- .12, eta: a -+ .25), tau = 1.6, 2, 3, s = .25, .5: the zeta minimum is always at v = tau/2; the eta maximum is at v = tau/2 (s = .5) or v = 0 (s = .25) (2000-point grid).
Consequence: once the location is proved, (C1) for s > 0 is a finite list of closed-form inequalities between values of log theta_1 at REAL points (v = 0) and log theta_4 at real points (v = tau/2), i.e. Jacobi-product inequalities of exactly the type proved for (C2). The location itself is a periodization statement of the (C2) kind: F on a vertical line is a finite combination of log|theta_1(b + iv)|, each the periodization in t = 2 pi v of an even function.
Difference from (C2): the combination is no longer a single ratio phi with a clean derivative; the sign pattern of the combined rho must be checked per line (two lines per loop type, explicit shifts). Not done.

## Shape of F on the shifted lines  (00:28)
On [0, tau/2] (F is even about both ends by symmetry), 3000-point grid, tau = 1, 1.6, 3, 6, s in [.02, .5] (25 values):
 - zeta lines (a +- .12): F decreasing in every case, so min at v = tau/2.
 - eta lines (a -+ .25): F decreasing, increasing, or decreasing then increasing (one sign change, a valley), never a hump. So the max is at v = 0 or v = tau/2.
Hence (C1) for s > 0 is equivalent to: [zeta value at tau/2] > max of [eta values at 0 and tau/2], with fixed explicit shifts, and these are closed-form theta_1 / theta_4 values at real points.
To prove: (a) the shapes, by the periodization argument of (C2) (zeta: combined rho >= 0 and decreasing beyond s0; eta: valley criterion); the tail bounds there are uniform in tau because P = 2 pi tau >= 2 pi; (b) the endpoint inequality, by Jacobi products. Shapes look tau-uniform (same pattern from tau = 1 to 6), so a proof for all tau >= 1 at once is plausible.

## Endpoint inequality with FIXED shifts (.12, .25): fails for s < .5  (00:33)
gap/e^{-pi tau} at s = .05, .1, .25, .5: tau 1: -17 -14 -5.1 +5.2; tau 2: -409 -347 -160 +5.4; tau 5: -5e6 -4e6 -2e6 +5.47.
At s = .5 the fixed shifts work uniformly (constant -> 5.47). For s < .5 the eta value at v = 0 on a line shifted by .25 is far too high (it does not decay with tau). So the shifts must depend on s, going to 0 as s -> 0 (the c1shift optima: zeta .085-.14, eta .175-.30 for s = .125-.5; straight at s = 0). A uniform proof needs an explicit delta(s) and the shape statements along that family. Not done.

## (C1) for every tau: the MIDPOINT lines  (00:45)
Take the vertical lines half-way between singular points: zeta loops Re u = 1/3 (strip of q = 1/6) and Re u = 4/3 (strip of q = 3/2); eta loops Re u = 1 (strip of p = 7/6) and Re u = 2/3 (strip of p = 1/2). They pass through no singular point and lie in the right strips.
Numerical facts (tau = 1, 2, 5): log|R| is CONSTANT on these four lines (range 2e-15), with the same constant on zeta and eta lines (gap 0 at s = 0). So on them F = const + s X(u), X(u) = 2 log|E(5/6,u)| - log|E(1/6,u)| - log|E(1/2,u)|.
Exact reduction to (C2)'s function Z(v) = log|theta_1(1/2+iv)/theta_1(1/6+iv)|: with |theta_1(1-b+iv)| = |theta_1(b+iv)| (real nome),
   on Re u = 1/3:  X = 2 log|theta_1(1/2+iv)| - 2 log|theta_1(1/6+iv)| = 2 Z(v);
   on Re u = 1:    X = log|theta_1(1/6+iv)| - log|theta_1(1/2+iv)| = -Z(v);   (Re u = 4/3, 2/3 by symmetry).
Z has its minimum at v = tau/2 (PROVED above, all tau >= 1; PROOF.md for tau <= 1). Hence min over the zeta lines = 2s Z(tau/2), max over the eta lines = -s Z(tau/2), and
   gap(s) = 3 s Z(tau/2) = 3 s sum_n phi(q^{2n-1}),  phi(x) = log[(1+x)^2/(1-x+x^2)] > 0,  q = e^{-pi tau};
 so gap(s) ~ 9 s e^{-pi tau} > 0 for every s > 0 and every tau. Numerics: gap/(s e^{-pi tau}) = 8.82 (tau 1), 8.99 (2), 9.00 (5), flat in s, as predicted.
Near s = 0 use straight loops (gap 2M > 0, PROVED for all tau, continuous in s). So for each tau the best of (straight, midpoint) gives a positive gap on all of [0, 1/2].
Still to check before claiming Theorem H for all tau:
 (a) a proof that log|R| is constant on the midpoint lines (numerically exact; should be a reflection symmetry u -> 2/3 - conj(u) etc. swapping poles and zeros);
 (b) Theorem H's E^dbl bound compares an eta level at the column point s' with a zeta level at the row point s; with loops switching between straight and midpoint families the mixed bound e(s') - zeta(s) must be redone as in PROOF.md;
 (c) the other two rays by the 3-fold symmetry.
If (a)-(c) hold, (C1) and (C2) hold for every tau > 0 and Theorem H (hence Lemma T, Theorem GF, the pointwise law) has no restriction on tau.
(a) DONE: the reflection sigma(u) = 2/3 - conj(u) fixes Re u = 1/3 and maps the poles q = (1/6, 3/2, 5/6) of R to the zeros (1/2, 7/6, 11/6) (mod 2) and back. Real nome, so Eh(conj) = conj(Eh); hence |R(sigma u)| = c/|R(u)| with a constant c, and on the fixed line |R|^2 = c. Same for Re u = 1 (sigma(u) = 2 - conj(u)) and the other two lines. Remaining: (b), (c).
(b) DONE. PROOF.md step 3 handles mixed points with the weight exp(N phi(s)), phi(s) = X s, which must lie strictly between e(s) and zeta(s) for every s; the same weight's Lipschitz constant X is what (C2) controls in E^loc. With the midpoint lines: e(s) = -s Z, zeta(s) = 2 s Z (Z = Z(tau/2), additive constant 0 since F = 0 on Re u = 1/3 for this direction), and
   zeta(s) - X s = s (2Z - X) > 0   <=>  (C2) at v = tau/2  (PROVED for all tau),
   X s - e(s)   = s (X + Z) > 0     since X = log[theta_4(1/3)/theta_4(0)] > 0.
So the SAME weight phi = X s works on the midpoint family; near s = 0 the straight loops give margins -> M > 0 at s = 0 (PROVED for all tau), positive on some [0, s1(tau)] by continuity. Hence for each tau the weighted E^dbl bound holds with some kappa(tau) > 0, and E^loc is unchanged (same weight, (C2)).
(c) The other two rays: by the same 3-fold rotation symmetry used in PROOF.md ("and rotations"); nothing tau-specific.
CONCLUSION (candidate): Theorem H holds for every tau > 0 (its statement already says "or any tau with (C1), (C2)"; both are now proved for all tau). Hence Lemma T, Theorem GF and the pointwise law P(k) = DG(k)(1 + O(e^{-c sqrt N})) hold for every tau > 0 under (S). kappa(tau) ~ e^{-pi tau} degenerates as tau -> infinity, matching the weak-gas numerics (hexC_tau12: correlation length ~33 at tau = 1.2). Checked only by me.

## Hostile read of the all-tau extension  (00:52)
1. Loop moves: zeta 1/6 -> 1/3 and 3/2 -> 4/3, eta 1/2 -> 2/3 and 7/6 -> 1. No loop crosses a singular point, and the left-right order of zeta and eta loops is unchanged (1/3 < 2/3, 1 < 4/3), so no new residues at zeta = eta at all. OK.
2. X on the lines, redone by hand: on Re u = 1/3 the arguments u - alpha are -1/2+iv, 1/6+iv, -1/6+iv; with |theta_1(-b+iv)| = |theta_1(b+iv)| (conjugation, real nome) X = 2Z. On Re u = 1: 1/6+iv, 5/6+iv, 1/2+iv, |theta_1(5/6+iv)| = |theta_1(-1/6+iv)| (period 1): X = -Z. OK.
3. Where else tau <= 1 is used: Theorem L ("all twists") and Theorem M state tau <= 1 but use tau only through steps 5-8 of Theorem H, i.e. through (C1), (C2). PROOF.md line 51 already says "Large tau (small gap) needs better loops than straight ones": the midpoint lines are those loops.
4. Large twists in Lemma T (|l| <= lambda_0 N): the level estimate loses e^{C_0 |l|}, so lambda_0 < kappa(tau)/C_0 with kappa(tau) ~ e^{-pi tau}. tau-dependent constants only.
No flaw found. Candidate: Theorems H, L, M, Lemma T, Theorem GF and the pointwise law for every tau > 0 under (S).

## (S) for the regular hexagon, every tau, without van Horssen-Kuijlaars  (01:00)
F = log|R| on the double cover C/(2Z + i tau Z). The reflections u -> 2k/3 - conj(u) swap the poles and zeros of R (shown above for k = 1/2... i.e. the lines Re u = j/3, j = 0..5), so F = 0 on the six lines Re u = j/3 (PROOF.md, step 8, uses two of them).
Between two consecutive lines there is exactly one singular point: a pole of R (F -> +inf) in (0,1/3), (2/3,1), (4/3,5/3), a zero (F -> -inf) in the other three strips. F is harmonic in each open strip minus its point, periodic in v, and 0 on the boundary lines; by the maximum principle F > 0 in the three "pole" strips and F < 0 in the three "zero" strips.
Hence on the compact oval O (a closed horizontal curve of length 2 crossing all six strips) F changes sign exactly six times, at Re u = j/3. So (S) holds for the regular hexagon for every tau > 0, by a self-contained argument.
Consequence: for the regular hexagon, Theorem 1.3 of the free energy manuscript, Theorem GF and the pointwise law hold for every tau > 0 with no remaining hypothesis (candidate; checked only by me). For unequal sides (S) is a genuine phase condition (it fails beyond a range, e.g. tau = 1, sides (1, .887, .887) is close to its end).

## Hostile re-read of the pointwise law (01:15): a gap and its repair
Gap: the "Noise tails" section bounds the mass of S_F BETWEEN bumps (periodic test function g), then states P(k) = DG(k)(1 + O(e^{-c sqrt N})). Between-bump smallness alone does not give the mass of each bump: a real tilt only sees P(k) up to factors e^{|l| w} (w = bump width), and Laplace inversion in real l is unstable.
Repair (non-periodic Fourier inversion). By Lemma T at complex twist, E e^{z S_F} = Theta(z) e^{B(z)} (1 + O(N e^{-cN})) on the whole strip |Re z| <= lambda_0 N, |Im z| <= eps N^2 (not only at z = l + 2 pi i m). Let h_k be a smooth (Gevrey) bump, 1 on k + c + [-1/8, 1/8], 0 outside k + c + [-1/4, 1/4]. Then
   P_l(bump k) = integral_{|xi| <= M} mu_l^(xi) h_k^(xi) d xi + O(e^{-c sqrt M}),  M = eps' N,
with mu_l the tilted law of S_F. Insert Theta(i xi) = sum_j DG(j) e^{i xi (j+c)}: the main term is sum_j DG_l(j) (nu_l * h_k)(j + c), nu_l the inverse transform of e^{B(l + i xi) - B(l)} on |xi| <= M. For |xi| <= eps' N, B(l + i xi) - B(l) - i xi a_N(l) = O(xi^2/N^2) = O(eps'^2), so nu_l is a smoothed point mass at a_N(l) (= the gas offset, absorbed in c) of width O(1/N) up to e^{-c sqrt N}; only j = k contributes. Hence
   P_l(bump k) = DG_l(k) (1 + O(1/N)) + O(e^{-c sqrt N}),
and the O(1/N) is the internal width effect, which cancels in ratios P(k+1)/P(k) only to O(1/N) as well.
Corrected statement: P(k) = DG(k) (1 + O(1/N)) + O(e^{-c sqrt N}) (additive, relative to total mass); with a tilt l, the same for k in the window |k - tau l/(4 pi)| = O(1) around any point up to |k| <= c N. The earlier relative e^{-c sqrt N} claim is WITHDRAWN: the O(1/N) is the honest leading error of this argument. Getting rid of it needs the exact width structure of the bumps, i.e. window-size (B) again.
Note: the (100) statement (Theorem GF) is unaffected.
CORRECTION to the line above (01:20): the O(1/N) was my error. h_k = 1 on k + c + [-1/8, 1/8] and nu_l has width O(1/N), so (nu_l * h_k)(k + c) = nu_l^(0) + (tails) = 1 + O(e^{-c sqrt N}) exactly (nu_l^(0) = e^{B(l) - B(l)} = 1); no width effect. So
   P_l(bump k) = DG_l(k) + O(e^{-c sqrt N})   (additive), for every real l with |l| <= lambda_0 N,
and choosing l with tau l/(4 pi) near k makes DG_l(k) of order 1: relative error e^{-c sqrt N} for |k| <= c N. For |k| >> N both sides are below e^{-cN^2}-type Gaussian tails anyway. The pointwise law stands in this form; only the relative claim "for all k" is narrowed to |k| <= c N.

## Midpoint lines for a general direction x (toward unequal sides)  (01:30)
For any x with x_0 + x_1 + x_2 = 0, on the zeta line Re u = 1/3 the arguments u - alpha_k are 1/6, -1/6, -1/2 (+iv), so sum_k x_k log|E(alpha_k,u)| = (x_0 + x_1) L_6 + x_2 L_2 = x_2 Z(v) (L_b = log|theta_1(b+iv)|). On the eta line Re u = 1 the arguments are 5/6, 1/2, 1/6: the sum is x_1 Z(v). Hence for EVERY x
   F_x = c + x_2 Z(v) on Re u = 1/3,   F_x = c + x_1 Z(v) on Re u = 1,
with Z minimal at v = tau/2 (Z_h := Z(tau/2) > 0) and maximal at v = 0 (Z(0) = log 2 + O(q)). So with a = x_2, b = x_1:
   min_zeta = c + a Z_h if a >= 0, c + a Z(0) if a < 0;   max_eta = c + b Z(0) if b > 0, c + b Z_h if b <= 0.
Gap > 0 iff a > b in the regime a >= 0 >= b (gap (a - b) Z_h), and fails or needs Z(0) - Z_h in the other regimes.
For the regular hexagon the rays have a = 2s, b = -s (and rotations): first regime. For unequal sides the centre sits at x = x0 != 0 and (a, b) = (x0_2 + x_2, x0_1 + x_1); the midpoint trick gives all tau exactly when the shifted point stays in the regime a >= 0 >= b with a > b on each ray of the chart structure. This is an explicit condition on the side lengths, not checked. Note: (S) for unequal sides is a separate phase condition.
CORRECTION (01:40): unequal sides do NOT enter as a shifted point x0. They change the exponents of R: F = sum_k A_k s_k log|Eh(alpha_k,u)/Eh(alpha_k+1,u)| + <x, log|E|>, and the extra part (A_k - mean) * log|Eh ratio| is not of the log|E| form, so log|R_A| is no longer constant on the midpoint lines and the sign-condition reduction above is wrong for unequal sides. Withdrawn.
Numerics (hexproof/c1bent_A.py, bent loops, one ray only): sides (1,1,1), tau 1.6: unchanged (+.0042 ... +.0375). Sides (1,.95,.95): tau 1: +.031 ... +.223; tau 1.6: gap at s = 0 is 0.0000 (to 4 digits), positive for s > 0. So at tau = 1.6 these sides sit at (or past) the edge of the one-gas phase on this ray; consistent with (S) being a genuine phase condition for unequal sides. The other two rays (no longer symmetric) not tested. Unequal sides beyond tau = 1: open.

## e^{-cN} after all, without window-size (B)  (01:55, candidate)
The obstacle to truncating at M = eps N^2 was that B(l + i y) - B(l) = O(y^2/N^2) is not small. It need not be small, only BOUNDED, and it is:
1. At the lattice points y = 2 pi m: |Theta(l + 2 pi i m)| = Theta(l) exactly (k integer, common phase e^{2 pi i m c}), and |E e^{z S_F}| <= E e^{l S_F}. So Re B(l + 2 pi i m) <= B(l) + O(N e^{-cN}).
2. Between them, B'' = a_N' = O(1/N^2) on the strip, and a_N(l) is real for real l, so
   B(l+iy) - B(l+2 pi i m) = i (y - 2 pi m) a_N(l) + O(|y - 2 pi m| |y| / N^2) = (imaginary) + O(eps)   for |y| <= eps N^2.
   Hence |e^{B(l+iy) - B(l)}| <= e^{O(eps)} on the whole strip.
3. Fourier inversion with the Gevrey bump h_k (1 near k+c, 0 beyond distance 1/4), truncated at M = eps N^2: tail <= e^{-c sqrt M} = e^{-c' N}. Main term sum_j DG_l(j) int_{|xi| <= M} e^{i xi (j-k)} e^{B(l+i xi) - B(l)} h_0^(xi) d xi.
4. j = k: h_0 = 1 near 0 and the transform of e^{B - B(l)} is a probability-normalised bump (value 1 at xi = 0): gives 1 + O(e^{-c'N}).
   j != k: shift the contour xi -> xi + i eta sign(j-k), eta = c'' N. Then e^{i xi (j-k)} gains e^{-eta |j-k|}; h_0^ (Gevrey, support in [-1/4,1/4]) loses at most e^{eta/4}; e^{B} at real part l -+ eta stays bounded by 1.-2. applied at that real part (|l -+ eta| <= lambda_0 N), times e^{-+eta a_N + O(eta^2/N^2)} with |a_N| the gas offset, already absorbed in c (|a_N - c| small). The vertical segments at |xi| = M cost e^{-c sqrt M + eta/4}, small for c'' small against sqrt(eps). Net: e^{-c N |j-k|}.
Result (candidate): P_l(bump k) = DG_l(k) + O(e^{-cN}), additive, for |l| <= lambda_0 N; relative error e^{-cN} for |k| <= c N.
This corrects the earlier claim (01:18) that e^{-cN} is equivalent to window-size (B): that was true of the Chernoff route, not of this one. (B) itself (conditional independence of the noise and the label) is still not proved and is no longer needed.
Weak points for a hostile read: the O(1/N^2) bound on a_N' over the WHOLE strip |Im z| <= eps N^2 (facet rigidity at complex field 2 pi eps per face), and the Gevrey contour shift bookkeeping.

## Hostile read of the e^{-cN} argument  (02:10)
Flaw found: Theta(z) = sum_k DG(k) e^{z(k+c)} is a theta function of z and HAS zeros (a lattice in C). Off the lines Im z = 2 pi m nothing prevents Theta(l + iy) = 0 for real y. There det K_z = 0 (E e^{z S_F} ~ 0), Lemma T's parametrix (with T_z(z_N) in a denominator) is singular, and a relative-error identity E e^{z S_F} = Theta(z) e^{B(z)} (1 + err) is meaningless. The earlier sections used only z = l + 2 pi i m (where |Theta| = Theta(l) > 0) or tacitly assumed no zeros. Same issue affects the e^{-c sqrt N} repair at 01:15 (it used general xi).
Repair.
(i) B is defined LOCALLY: B(z) = integral of a_N, and a_N is computed from the full-lattice gas model with face field z/|F| (Lemma T near the window). That model has no theta factor, so B is analytic on the whole rectangle |Re z| <= lambda_0 N, |Im z| <= eps N^2 (field per face <= lambda_0/N + eps, inside the rigidity neighbourhood), whatever the zeros of Theta.
(ii) The bound |e^{B(l'+iy) - B(l')}| <= e^{O(eps)} uses only the lattice points y = 2 pi m, where |Theta(l' + 2 pi i m)| = Theta(l') > 0 for EVERY real l', plus B'' = O(1/N^2). Valid on the whole rectangle.
(iii) The identity mu^ = Theta e^{B} (1 + err) is used only on the integration line Re z = l. Choose l off the (discrete, N-independent mod the real period) set of real parts of the zeros of Theta: then |Theta(l+iy)| >= delta Theta(l) for all real y (periodic in y), Lemma T holds on that line with a margin, and the identity holds there. For a given k pick such an l with tau l/(4 pi) within O(1) of k.
(iv) The contour shift for j != k is applied to e^{B - B(l)} h_0^, which is analytic by (i) and bounded by (ii); Theta is not shifted (it was already expanded into the exact exponentials e^{z(j+c)}). No residues.
With (i)-(iv) both the e^{-c sqrt N} and the e^{-cN} versions go through. Status: candidate, P_l(bump k) = DG_l(k) + O(e^{-cN}). The remaining weak point is still the O(1/N^2) bound on a_N' over the full complex rectangle.

## The weak point: a_N' = O(1/N^2) on the full rectangle  (02:20)
Write z = l + iy, |y| <= eps N^2. The window field z/|F| on faces is gauge equivalent to (far part) a cut twist e^{z} plus (near part) the local face field zeta = z/|F|, |zeta| <= lambda_0/N + eps.
- The far part sees z only through e^{+-z} on cut edges, i.e. through l + i (y mod 2 pi): a COMPACT range of imaginary twists. So the parametrix of Theorems H/L is needed only for twists l + i y', |y'| <= pi, which is the range already used (with l chosen off the zeros of Theta, repair (iii)). Large |y| costs nothing far away.
- The near part is the full-lattice gas model at a complex face field zeta with |zeta| <= eps + o(1), analytic for |zeta| < r0 (gas kernel, gap). By facet rigidity E_zeta[h(f) - h(f0)] = phi_f(zeta) is bounded uniformly in f (no term growing with |f - f0|), and by Cauchy's estimate on the disc of radius r0, |d phi_f/d zeta| <= C/r0 uniformly.
Hence a_N'(z) = (1/|F|) sum_f (1/|F|) phi_f'(zeta) = O(1/N^2) on the whole rectangle, provided eps < r0/2. No new estimate is needed beyond Lemma T (far part, compact twist range) and analyticity + rigidity of the gas (near part).
Status: the e^{-cN} pointwise law is a candidate with no known gap. Checked only by me.

## Unequal sides, any tau: already covered by Theorem FF  (02:30)
ONEGAS_PROOF.md, Theorem FF (candidate, inside the project only): one-angle class, ANY tau > 0, three different sides allowed, under (S): E e^{l(h(f)-m_N)} = C(l) Th_{l'}(z_N)/Th_0(z_N) + O(e^{-kappa N}) for l in compact sets. It does not use straight loops; the level separation comes from a weight phi built on the gas region (A2, stream-function type), which is why it has no tau restriction. So the bent/shifted/midpoint-loop work was needed only to put Theorem H (regular hexagon, straight loops) on the same footing; for unequal sides it is superseded by FF.
Ratio-method chain for unequal sides: Lemma T needs FF's parametrix with a twist of size lambda N (as Theorem H was used for the regular hexagon). FF's error bound is in the weighted norm with weight N phi; a twist l adds e^{C_0 |l|} as before, so |l| <= lambda_0 N with lambda_0 < kappa/C_0. The rest (GF, complex twists, rigidity, the e^{-cN} pointwise law) uses only the local gas model and the theta structure, which are the same. So, candidate: Theorem GF and the pointwise law P(k) = DG(k) + O(e^{-cN}) for every hexagon of the one-angle class with one gas region (S), every tau > 0. The regular hexagon's (S) is proved (reflection + maximum principle); for other sides (S) is a phase condition.
Not done: an explicit check that FF's construction (A2 weight, charts) tolerates the large twist with the stated e^{C_0|l|} loss.

## Registered unequal-sides test (hexC_uneq.py, sides (1,.9,.9), tau .5)  (02:40) -- INCONCLUSIVE (test design)
|exp(c_N - c_{3N/2}) - 1|: N 12: 8.7; 16: 8e-5; 20: 46; 24: 1e4. Not a decay pattern. Cause (as anticipated in the registration): the script compares against the regular-hexagon normalisation (height baseline z N/2, window at the face 0, label lattice Z - N/2). For unequal sides z_N = -t + (1/2)(A_0 - A_1 + A_2) is unchanged, but the gas region is not centred at face 0 and its limit-shape height is not N/2, so the baseline is off by an amount that grows with N; the rounding .9 N also changes parity irregularly (N = 16 happens to fit). A valid test needs FF's m_N and the window at N x_1. Not redone.

## Unequal sides, redesigned test (hexC_uneq2.py, registered 02:45)  -- PASS (limited)
Baseline-free quantity R_N = log|E e^{(l+2 pi i) S_F}| - log E e^{l S_F}, sides (1,.9,.9), tau .5, window m = 3 at face 0, l = 1:
 N 12: diff 7.9e-5 | 16: 5.2e-5 | 20: 1.8e-6 | 24: 6.8e-8 | 28: 4.4e-8 ; limit R = -.0675733.
Local and convergent (exponential decay with a slowdown at the last step, likely the .9 N rounding). Supports Lemma T at complex twist for unequal sides. Does NOT test the large twist l ~ lambda N (needs the gas centre N x_1 and FF's m_N); that remains the unchecked step.

## Unequal sides, LARGE twist (hexC_uneq3.py, registered 02:50)  -- PASS
Sides (1,.9,.9), tau .5, l = .1 N, window m = N//6 at face 0, baseline-free R_N as before:
 N 12 (l 1.2): diff 3.0e-5 | 18 (1.8): 9.0e-6 | 24 (2.4): 1.3e-7 | 30 (3.0): 3.5e-8.
Exponential decay with the twist growing proportionally to N: FF's machinery tolerates l ~ lambda N here. R_N itself falls like the inverse window area (-.127, -.068, -.040, -.028 ~ 1/m^2): the bump width shrinking, as predicted (Re Delta B = O(1/|F|)). The unchecked step for unequal sides now has numerical support (one shape, one tau). Not a proof.

## FF with a twist of size lambda N: the loss is e^{C_0|l|}  (03:00, candidate)
In FF (as in Theorem H) the twist enters the parametrix only through (a) the cut weights e^{+-l}, a gauge costing e^{|l|} per crossing of the cut, and (b) the kernel ratio Th_l(z + w)/Th_l(z) with |w| bounded (w = (eta - zeta)/2 on the loops). By Th_l(v) = e^{b l^2/4pi} e^{-lv} Th_0(v - b l/2pi),
   Th_l(z+w)/Th_l(z) = e^{-lw} Th_0(z + w - b l/2pi) / Th_0(z - b l/2pi),
so |ratio| <= e^{|l||w|} max|Th_0| / |Th_0(z - b l/2pi)|. The denominator is bounded below by delta > 0 as long as z - b l/2pi stays off the zeros of Th_0, i.e. for l off a discrete set (the same "good l" condition as repair (iii)). Hence every entry of the twisted parametrix, and of its error E, is at most C delta^{-1} e^{C_0 |l|} times the untwisted bound. FF's error is O(e^{-kappa N}) in the weighted norm (A2 weight), so the twisted error is O(e^{-(kappa - C_0 lambda) N}) for |l| <= lambda N, lambda < kappa/C_0. Nothing in FF's weight or charts depends on l.
So the ratio chain (Lemma T, GF, complex twists, the e^{-cN} pointwise law) holds for every hexagon of the class under (S), every tau, with l restricted to good values (enough for the inversion). Candidate; numerical support hexC_uneq2/3.

## Two gas regions: what the ratio method would need  (03:10)
Theorem BB (THEOREM_BB.md, candidate): beyond the threshold, E e^{l.(h_1,h_2)} = C_1 C_2 e^{l.mu_N} Th_{S,l}(z_N)/Th_S(z_N)(1 + o(1)), genus-2 period matrix S, z_N = (-t+NH, -t-NH). This already "goes backwards" to spectral data for two regions: the scale matrix of the 2D discrete Gaussian is read off S, and the shift is -t(1,1) + N H (1,-1) (matching the numerics of TWOGAS.md: z1 - z2 linear in N).
Obstacle for the (100) statement via Theorem GF: the ratio method needs a twist of size lambda N, which costs e^{C_0|l|} in the parametrix error. With one gas region the error is e^{-kappa N} and absorbs it. With two regions the liquid region between them makes the error only O(N^{-1/3}) (Theorem AA'), and e^{C_0 lambda N} N^{-1/3} is not small. Any cut from a gas window to the boundary, or between the two windows, crosses liquid.
Possible ways round (not tried): (1) cuts that run only through gas and frozen regions, if the geometry allows (frozen regions have exactly zero fluctuation, so a twist there may be free); (2) an analytic-Fredholm argument in l as in Theorem L, giving an O(1) twist range only, hence only the F_1 term near delta = 0, not the full quadratic. Open.
Route (1) killed (03:12): a gaseous facet is always surrounded by liquid (its boundary is part of the arctic curve between gas and liquid), so every cut from a gas window crosses liquid. Only route (2), O(1) twists, remains: it gives the shift (F_1) via BB but not the large-delta quadratic.
CORRECTION (03:15): the explanation above is inconsistent. With ONE gas region the cut also crosses liquid, yet Theorem H/FF has error e^{-kappa N} in the weighted norm (the weight, not the absence of liquid, controls it). So liquid is not why Theorem AA' only has O(N^{-1/3}); the source must be specific to the two-region construction (the branch points of the genus-2 double cover / the matching of the two local parametrices), see THEOREM_BB.md section 3. The route (1) kill above is withdrawn with it. Whether the two-region parametrix error can be made exponentially small, and hence whether the ratio method extends, is open; first step: locate where AA' loses N^{-1/3}.
Located (03:18): THEOREM_AA.md steps 5-6. The two-region approximate inverse is PATCHED from local kernels J(p), and at liquid points those decay only like 1/r; the inner cutoff r ~ N^{1/3} and the residual sum give O(N^{-1/3}). Theorem H/FF instead use a GLOBAL double-contour parametrix that inverts K exactly off the rays (Fay's identity), so liquid never enters the error. So the obstacle is a method artifact: what is missing is a global Fay-type parametrix on the genus-2 double cover (kernel S built from Th_S). If it exists with level separation as in FF, the error is e^{-kappa N}, the twist loss e^{C_0|l|} is absorbed, and the whole ratio chain (GF, pointwise law) goes through for two regions. Next target, not started.

## Registered test of GF on the strip, NON-lattice imaginary twists (hexC_strip.py, 03:00)  -- PASS
Regular hexagon, tau .5, l = N/4 + .37 (off the theta zeros), z = l + i y with y = .05 N^2, .025 N^2, 1.0 (non-lattice); |exp(c_N - c_{3N/2}) - 1|:
 N 12: 2.3e-5 1.3e-5 7.9e-6 | 16: 5.3e-6 2.8e-6 1.5e-6 | 20: 9.6e-7 5.0e-7 2.2e-7 | 24: 1.3e-7 5.9e-8 1.9e-8
Exponential decay at imaginary twists growing like N^2 (y = 28.8 at N = 24). This is the key new input of the e^{-cN} argument (GF / Lemma T on the whole strip |Im z| <= eps N^2, with the large imaginary part harmless on the cut and local near the window). Supports the candidate pointwise law with error e^{-cN}.

## Direct pointwise test (pointwise.py, registered 03:10) -- INCONCLUSIVE (design)
Bump masses of the tilted law of S_F from exact characteristic functions on a y-grid, regular hexagon tau .5, l = .37: one bump carries .99986 / .99993 / .99994 (N = 12, 16, 20), neighbours 8e-5, 5e-5, 4e-5 and 6e-5, 2e-5, 1e-5; the DG prediction has .99997 and 3e-5. Two design faults: (i) at tau = .5 the discrete Gaussian is nearly a point mass (2 pi/tau = 12.6), so the test hardly sees its shape; (ii) the window offset was not subtracted, so the mean drifts with N (-.66, -.89, -1.11) and the script's alignment of P(k) with DG(k) is off by one bump. The leftover neighbour masses (~1e-5 ... 8e-5) are consistent with Fourier truncation error, not resolved. A meaningful version needs larger tau (wider law), the offset, and a finer y-grid. Not redone; the strip test (hexC_strip) is the stronger evidence.

## Direct pointwise test, redesigned (pointwise2.py, registered 09:00)  -- PASS for the two visible bumps
Regular hexagon, tau .5, t = .4 (two visible bumps), tilt l = .37, window m = N/4; bump masses from exact characteristic functions (|y| <= 12 pi), aligned with DG by the best integer shift:
 N 12: P = (.0529879, .9468046, 2.1e-4) | DG = (.0529866, .9470134, ~e^{-22})
 N 16: P = (.0529831, .9469011, 1.2e-4)
 N 20: P = (.0529842, .9469433, 7.3e-5)
The smaller bump agrees with Conjecture 7.1's discrete Gaussian to 1-2e-6 at every N; the deficit of the main bump equals the mass seen in the third window. That third-window mass (2.1e-4, 1.2e-4, 7.3e-5) is leakage of the main bump itself: with m = N/4 = 3 ... 5 the window average S_F has noise of width ~ 1/m, not small, and its tail reaches the next window; it falls as m grows. It is a finite-window effect of the test, not a correction to DG (DG has no mass there).
So: the pointwise law P(k) = DG(k) is confirmed directly, with t = .4 where the shape is visible, to ~1e-6 on the second bump.

## Pointwise test, unequal sides (pointwise_uneq.py, registered 09:05)  -- PASS (to 1e-5)
Sides (1,.9,.9), tau .5, t .4, window at face 0 (m = N/4), tilt .37:
 N 20: P = (.0529894, .9469685, 4.2e-5) | N 30: P = (.0529955, .9469972, 6.0e-6) | DG = (.0529866, .9470134, 0).
Small bump within 3e-6 (N = 20) and 9e-6 (N = 30) of the SAME discrete Gaussian as the regular hexagon: the shift e_0 = -t and the scale 2 pi/tau do not depend on the side lengths, as Conjecture 7.1 says. The slight growth 3e-6 -> 9e-6 is not explained (candidates: rounding of .9 N changes parity, window at face 0 not at the gas centre); within the predicted 1e-5.
Parity check (pointwise_uneq40.py, registered 09:20; N = 40 killed after 10 min): N 24 (sides 24,22,22 even): small bump .0529881 (1.5e-6 from DG); N 28 (28,25,25 odd): .0529956 (9e-6). With N 20 (even, 3e-6) and N 30 (odd, 9e-6): even sides <= 3e-6 and falling, odd sides 9e-6 flat. So the 9e-6 is a parity effect of the odd sides, not a failure of the law. Oddity to explain: N = 28 and N = 30 give the same mean (-3.1333) and the same masses to all printed digits; possibly the two sizes produce the same window geometry relative to the gas region after rounding. Not resolved. The flat 9e-6 for odd sides suggests the label lattice / offset changes slightly with the parity of A_1 + A_2 (a half-integer shift in a sub-leading term), which DG with the regular-hexagon t does not include.
Deconfounding (pointwise_deconf.py, registered 09:40). The earlier odd/even split was confounded with the window size (odd cases N 28, 30 both had m = 7; that is also why their outputs agreed to all digits: same window, exponentially converged). Swapped: N 28 (odd) with m 5: small bump .0529934 (6.8e-6 off); N 24 (even) with m 7: .0529890 (2.4e-6 off). Parity, not window size, decides: odd sides 7-9e-6, even sides <= 3e-6. The N 28 = N 30 coincidence is explained. The parity effect itself (a sub-leading half-integer shift for odd A_1 + A_2?) is not explained.
RESOLVED (pointwise_Y.py, registered 09:50): N 28 (odd sides), m 5, with y-range 18 pi instead of 12 pi: small bump .0529866, main .9470135, third 0: max difference from DG 1.2e-7. The 6.8e-6 moved to 1e-7, so it was Fourier truncation of the test (the smoothing scale is tied to Y), not parity. The "parity effect" above is WITHDRAWN. Unequal sides (1,.9,.9), odd side lengths: pointwise law = Conjecture 7.1's DG to 1.2e-7.

## Cold hostile read of the proof of Lemma T (11:25)
Read steps 1-4 again as a referee, looking for what the earlier reads did not cover.
1. Size of the smooth field: A on W_4 has |A| <= C lambda/eps per step; the Neumann series for Q needs lambda_0/eps small, i.e. lambda_0 << eps. Fine, but it means the twist range lambda_0 N is much smaller than the window size eps N: |l| <= lambda_0 N with lambda_0 << eps. State this explicitly.
2. The gluing in step 3 needs Q and P to agree on W_3 minus W_1 (both are used there). Q inverts the full-lattice gas matrix with field A, P inverts (approximately) the hexagon matrix with the cut twist. Entries Q(u,w), P(u,w) with u, w in the annulus agree up to e^{-c dist(u, region where the two matrices differ)}. The matrices differ (i) far out (Q has no hexagon boundary, no liquid) and (ii) inside W (P uses the cut twist, Q the smooth field). (ii) is at distance >= eps N. (i) is at distance >= the distance from W_4 to the edge of the gaseous facet, so W_4 must lie inside the facet with a margin of order N: eps must also be small compared with the facet size. Implicit in the proof, now stated.
3. Commutator rows [K, chi_1] P(., w) with w far away, possibly in the LIQUID: P(u,w) for u deep in the facet decays like e^{-c dist(u, facet boundary)} before reaching the liquid (where decay is only polynomial), so these rows are e^{-c' N} by 2. Fine.
4. Step 4 (Schur complement) needs (1 + E_SS) invertible with norm bounded: E_SS = O(e^{-c_1 N}). Fine.
No new flaw; two implicit conditions made explicit: lambda_0 << eps << (facet size). Both are compatible (choose eps first, then lambda_0).

## Cold hostile read of the proof of (A) and of Theorem GF's trace step (11:35)
1. Far part of the trace (step 3): uses K^{-1} = P_{l+l'} + O(e^{-cN}) on the cut edges outside W_3. The error is in Theorem H's WEIGHTED norm (weight e^{N phi(s)}); on a single edge (b,w) the weights of b and w differ by e^{O(1)}, so entrywise the error on the cut is still O(e^{-cN}). OK.
2. The cut runs through liquid and frozen parts on its way to the boundary. Theorem H's steps 6-7 are exact there (Fay's identity telescopes the sum along the straight cut; no asymptotics on the way), and only E^dbl corrections enter, bounded by the level estimate. Liquid parts cost nothing. OK.
3. Step 6 (from h(f0) to the label) uses (B) only for a finite set of edges near f0, and Fourier inversion in l' on a small circle. Theorem GF does not use step 6 at all (it works with S_F), so GF is independent of this step. OK.
4. "integer * l'" and the sign of the orientation: these are gauge choices fixed once for all N (checked numerically as constant mod 1 in N, steps2.out). OK.
No new flaw. Side remark: PROOF.md line 121 already proves log-concavity of a single height at every finite N (Ahlswede-Daykin on the lattice of height functions). It does not rescue the killed squeeze of GENUS2_PARAMETRIX.md section 15 (that failed for a different reason: linear bounds against a quadratic leading term).

## Cold hostile read: Theorem FF with a twist of size lambda N (11:45)
FF (ONEGAS_PROOF.md) is BB's machinery on the unbranched double cover: master formula with kappa_l = Th_l(z+(eta-zeta)/2)/(Th_l(z) Eh), a partition of the gas region into chart cells, weight phi from A2. Error sources (BB 5, as adapted in FF): (i) interfaces of the partition, e^{-gN}; (ii) cutoff circles of gas and frozen columns, e^{-kappa' r_0 N}. Rows inside a chart cell are EXACT (K E = delta), in particular in the liquid and near the gas boundary, where A2's weight has no slack (phi tends to the merging value). This is the difference from two regions: there the disc round the liquid triple point is a genuine error source with no slack (AA item 3); in FF "item 3 disappears".
The twist multiplies each error entry by at most e^{C_0 |l|} (kappa_l's theta quotient, |Re (eta-zeta)| bounded on the cycles; the cut weights e^{+-l} as a gauge). Every error source has exponential slack (g, kappa' r_0), so for |l| <= lambda_0 N with C_0 lambda_0 < min(g, kappa' r_0) the twisted error is still e^{-c N}. Rows without slack are exact and are not multiplied by anything.
Local part near the window (FF: "columns near f ... exact columns for |w-f| < R, then Neumann series"): for l ~ lambda N this is replaced by Lemma T's smooth window field (|A| <= C lambda/eps), same as for the regular hexagon.
Good l: kappa_l needs Th_l(z_N) != 0 (as in section "FF with a twist").
No flaw. The large-twist FF, hence the ratio chain for unequal sides under (S), stands as a candidate; numerical support hexC_uneq3, pointwise_uneq*, pointwise_Y.
All core steps of the one-region chain have now had one cold hostile read by me: Lemma T, (A), GF trace, complex twists, rigidity, strip bound, all-tau extension, FF large twist.
