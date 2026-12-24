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
