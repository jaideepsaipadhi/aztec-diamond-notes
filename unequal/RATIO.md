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

## (A) P^{(l)}(label=k+1)/P^{(l)}(label=k) = DG ratio with shift z - bl/2pi, for k within O(1) of the centre
Key identity: T_l(v) = e^{b l^2/4pi} e^{-lv} T_0(v - bl/2pi). Apply Theorem H (hexagon) / Lemma int + Theorem G (Aztec) to P^{(l)}: an additional SMALL cut tilt l' gives E^{(l)} e^{l'(h(f0)-m)} = C_l(l') T_{l+l'}(z)/T_l(z) (1+O(e^{-cN})); C_l(l') is the local noise of h(f0), removed by (B) exactly as in Theorem H; what remains is the discrete Gaussian with the moved shift.
Missing: Theorem H's error bounds uniformly in the base tilt |l| <= lambda_0 N (cross terms are (e^{l'}-1)G with l' small: same as Theorem H).

## Conclusion
(A) x e^{-l} x (B): completing the square removes l exactly, giving the untilted ratio for every k with |k| <= delta_0 N (choose l = l(k)). Product over k, normalisation from |k| <= C (Theorems H/FF).
