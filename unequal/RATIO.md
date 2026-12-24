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
