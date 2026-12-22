# Two boundary dents on the periodic Aztec diamond: crossing theorem and bubble height

**Status.** Written argument, numerically checked, one internal hostile read (NOTES 12.55: one wrong step found and replaced), no outside referee.
**Earlier work.** Ciucu–Krattenthaler (with an appendix by Larsen), "Boundary dents, the arctic circle and the arctic ellipse", arXiv 2308.06863, prove for UNIFORM weights that the ratio Z(A')/Z(A) has two
regimes, according to whether the segment b–w avoids or crosses the arctic circle; in the first it is asymptotically a Delannoy number, i.e. the direct term J. Theorem A is the genus-one periodic analogue
of that dichotomy, by a different method. The condition is the same: s_b = s_w = u says dΛ_b(u) = dΛ_w(u) = 0, i.e. the segment lies on the tangent line of the arctic curve with parameter u
(tangent.py: agrees with tangency to the inscribed circle to 4 digits in the uniform limit). The swap in Lemma 1 is the usual double-dimer argument. Theorems B and C were not found in a short search
(two web searches and one arXiv-type search), which is not proof that they are new. Input from the literature: the exact inverse Kasteleyn formula
(Boutillier–de Tilière; Berggren–Borodin–George arXiv 2605.03896, eq. (4.5)). This version removes hypothesis (H) of the first version (51bc6cc).

## Setting
Σ = C/(Z+iTZ), outer oval A0 = R/Z, inner oval A1 = {Im u = T/2}, Σ+ the closed annulus between them, σ = conjugation. E(x,u) = θ1(u−x)/θ1'(0), θ = θ3.
Fock weights, one angle per strand family, a < β < g < δ < a+1 on A0, t real (quarter-spaced angles: the two-periodic Aztec diamond).
Size n. Position X = (X1,Y) in [0,1]²: X1 from the left side, Y from the top. Dents: black b at (p,0), white w at (0,r), 0 < p,r < 1. A the diamond, A' = A minus {b,w}.

    Λ_X = X1 log|E(a,·)| + (1−X1) log|E(g,·)| − Y log|E(β,·)| − (1−Y) log|E(δ,·)|,   Λ_b = Λ_(p,0),  Λ_w = Λ_(0,r),   h = Λ_w − Λ_b.

Coefficients sum to 0 and angles are real, so these are single-valued, harmonic off the angles, σ-invariant.
s_b = the maximum of Λ_b on (a,g), s_w = the minimum of Λ_w on (δ−1,β), u* = the minimum of h on (a,β); each is the only critical point of its function there
(3, 3, 4 zeros in all, at least two on A1; h has its remaining one in (g,δ)). c_b = Λ_b(s_b), c_w = Λ_w(s_w).
For x black, y white, g_{x,y} is the whole-plane form: a bounded prefactor times exp n(Λ_y − Λ_x + i·conj). J = −(1/2πi)∮_a g_{b,w}.

**Theorem A.** r := [Λ_b(s_b) − Λ_b(u*)] + [Λ_w(u*) − Λ_w(s_w)] > 0 whenever s_b ≠ s_w.
(1) If s_b < s_w: K⁻¹(b,w) = J(1 + O(√n e^{−nr})), J ≍ n^{−1/2} e^{n h(u*)}.  (2) If s_w < s_b: K⁻¹(b,w) = O(e^{n(c_w−c_b)}).

**Theorem B.** Let s_b < s_w and let f be a face at a fixed position in the open rectangle (p,1)×(r,1). Heights in A and A' are normalised on the bottom-right part of the boundary.
Then for every ε > 0, the total variation distance between the laws of the height at f in A and in A' is O(e^{−n(r−ε)}).
In particular the dents leave the law of the bubble height, including its discrete-Gaussian shift, unchanged up to an exponentially small error.

## Lemma 1 (swap coupling; any finite planar bipartite graph with positive weights, b and w on the outer face)
There is a coupling of random tilings M of A and M' of A' and a simple path P from b to w such that the heights differ by one unit, of fixed sign, on the side of P away from
the reference arc, and agree on the other side. So with q(f) = P(P separates f from the reference arc),

    TV(h(f), h'(f)) ≤ q(f) = |E h'(f) − E h(f)|.

*Proof.* Take M, M' independent. M ∪ M' consists of double edges, loops, and one path P from b to w (b and w are covered only by M). Given the superposition, P is split between M and M' in
the only possible way, and each loop is split in one of two ways, independently with probability 1/2, since swapping a loop does not change the product of weights.
Let M' use on every loop the same choice as M instead of the opposite one: both marginals are unchanged, and the tilings now differ only along P. ∎

q(f) is a first moment. Summing edge probabilities over a cut from f to the reference arc, and using K_{A'}⁻¹(x,y) = K⁻¹(x,y) − K⁻¹(x,w)K⁻¹(b,y)/K⁻¹(b,w):

    q(f) = | Σ_{(y,x) in cut} ± K(y,x) K⁻¹(x,w) K⁻¹(b,y) | / |K⁻¹(b,w)|.                                  (*)

## Lemma 2 (reflection)
Let G be a meromorphic form on Σ, and C = π − σπ for a path π in Σ+ with ends on A0. Then ∫_C G does not change if (i) loops round A1 are added to π, or (ii) an end of π is moved along A0
without crossing a pole of G. *Proof.* σ fixes A0 and A1 pointwise, so the added pieces cancel against their images. ∎

**Consequence.** Let H be a combination of the Λ's, G = O(1)e^{n(H + i conj)}, and suppose the two angles where H = −∞ are neighbours on A0. Let π run between points x1, x2 with H(x_i) ≤ M, or
from such a point x1 to a point of A0 that can be moved to these angles without crossing a pole. Then ∫_{π−σπ} G = O(e^{nM}). *Proof.* By the maximum principle the component of
{H < H(x_i)} next to x_i contains one of the two angles. Replace π by paths from x_i to them inside {H ≤ M}; by Lemma 2 the piece of A0 between them contributes nothing. ∎

## Lemma 3 (contours for every X)
Let c_X = inf{c : a and g are joined in {Λ_X ≤ c}}. For c < c_X there is a σ-invariant region N' containing a but not g with Λ_X ≥ c on ∂N'. For c > c_X there is a σ-invariant region N containing
β but not δ with Λ_X ≤ c on ∂N. *Proof.* First: a small neighbourhood of the component of {Λ_X ≤ c} containing a (of a itself if Λ_X(a) > c). Second: a and g are joined in {Λ_X ≤ c'} for some
c' < c. Were β, δ joined in {Λ_X ≥ c}, fold both paths into Σ+; their ends interlace on A0, so they would meet. Take a neighbourhood of the component of {Λ_X ≥ c} containing β. ∎
The boundaries can be moved off the angles. Then they work, with c changed by ε, for all positions near X; by compactness finitely many contours, with constants c̃_X, serve for all X in [0,1]².
No distinction between frozen, rough and gas positions is needed.

## Proof of Theorem A
*Formula.* K⁻¹(x,y) = −∬ω_{x,y} − 1{a and β are both poles of g_{x,y}} (1/2πi)∮_a g_{x,y}, ζ on a small circle round a, η on one round β,
|ω| ≤ C|E(ζ,η)|⁻¹ e^{n(Λ_y(η) − Λ_x(ζ))} away from the angles; ζ-poles a, g; η-poles β, δ. (θ(−t+D) in the denominator has real argument, hence is bounded below.)
*r > 0.* u* lies in (a,β), inside both (a,g) and (δ−1,β). So Λ_b(u*) ≤ c_b, Λ_w(u*) ≥ c_w, not both equalities.
*Contours.* {Λ_b > c_b} is connected (δ is the only point where Λ_b = +∞) and has two conjugate sectors at s_b. Join s_b to δ in it and fold: p_b in Σ+ with Λ_b ≥ c_b. Likewise p_w from s_w to g
with Λ_w ≤ c_w. C_b = p_b − σp_b cuts off a from g, C_w = p_w − σp_w cuts off β from δ. The double integral over C_b × C_w is O(e^{n(c_w−c_b)}).
*Residues.* These are ∫g_{b,w} over the parts of C_b inside the region of C_w. h = −∞ at the neighbouring angles g, δ, and h ≤ c_w − c_b where the contours meet.
If s_b < s_w, both ends of p_b are outside that region, and the consequence of Lemma 2 bounds every part by O(e^{n(c_w−c_b)}), leaving J. If s_w < s_b, the part through s_b combines with J into a
path from an intersection point to δ and its conjugate, bounded in the same way. (First take the crossing points of C_b, C_w with A0 inside (a,β); sliding them to s_b > β or s_w < a
changes nothing, because ω has no ζ-pole at β, no η-pole at a, and the remaining single integral stays away from both.)
*Leading term.* From u* there is a path to g or δ in {h < h(u*)}; with its conjugate it separates a from β, so it computes ∮_a up to sign. u* is a simple critical point, and the prefactor is a product
of θ3 at real points, bounded below. Laplace's method gives J ≍ n^{−1/2}e^{n h(u*)}. ∎

## Proof of Theorem B
Since a < s_b < s_w < β, the zero s_b lies in (a,β), and so does s_w. Take a cut from f to the bottom side with X1 ≥ p+κ and Y ≥ r+κ. Claim, uniformly on the cut:

    |K⁻¹(b,y)| ≤ C e^{n(c̃_X − c_b + 2ε)},     |K⁻¹(x,w)| ≤ C e^{n(c_w − c̃_X + 2ε)}.

*First bound.* g_{b,y} has poles only at β, g (X1 > p), so the single-integral term is absent. Move η to ∂N (Lemma 3) with ζ still near a: a residue here is a multiple of ∮_a g_{b,y} = 0. Then move ζ
to C_b; the only ζ-pole inside is a. The double integral is as claimed. The residues are ∫g_{b,y} over C_b ∩ N. There H = Λ_X − Λ_b equals −∞ at the neighbouring angles δ, a, and H ≤ c̃_X − c_b + ε
at the points of C_b ∩ ∂N. The part through s_b, if any, ends on A0 at s_b in (a,β), and can be moved to a without crossing a pole. Lemma 2 applies to every part.
*Second bound.* The same with roles exchanged: g_{x,w} has poles only at a, δ (Y > r); H = Λ_w − Λ_X is −∞ at the neighbours β, g; s_w in (a,β) can be moved to β.
In (*) the constants c̃_X cancel. There are O(n) terms, so by Theorem A
q(f) = O(n^{3/2} e^{n(c_w − c_b + 4ε) − n h(u*)}) = O(n^{3/2} e^{−n(r−4ε)}). Lemma 1 finishes the proof. ∎

## Theorem C (before the crossing: the shift)
Let s_w < s_b, z = −t + n(g − β), z' = z + s_w − s_b, and S_z(x,y) = θ(z+y−x)/(θ(z)E(x,y)).

**(i) Partition function (proved).** Z(A')/Z(A) = |K⁻¹(b,w)| = (1+o(1)) · [θ(z')/θ(z)] · C_{b,w} e^{n(c_w−c_b)}/n, where C_{b,w} is explicit and does not involve z (fay.py).
*Proof.* In Theorem A(2) the contours leave s_b and s_w strictly downhill, so at their intersections, and hence on the single integrals, h < c_w − c_b strictly: these are exponentially smaller than
e^{n(c_w−c_b)}. Laplace's method at the two simple saddles gives the claim. All factors are real and non-zero. ∎
Since θ(z) = T^{−1/2} Σ_k e^{−π(k+z)²/T}, the factor θ(z')/θ(z) is the ratio of the partition functions of two discrete Gaussians, with scale 1/T and shifts differing by s_w − s_b.

**(ii) Bubble height.** Assume in addition that the weights are periodic and satisfy the assumptions of Berggren–Nicoletti [BN] (arXiv 2502.07241); this includes the two-periodic Aztec diamond. Assume that
part of the boundary of the gas facet lies in (p,1)×(r,1). Let Z, Z' be the discrete components of A and A' ([BN]: centred spatial average of the height over the gas facet). Then all moments of Z' are,
up to o(1), those of the centred discrete Gaussian P(k) ∝ e^{−π(k+z')²/T}; those of Z are the same with z ([BN] Theorem 1.2). So the scale is unchanged and the shift moves by exactly s_w − s_b.

*Inputs from the literature:* [BN] Lemmas 3.4, 3.6, 3.7 (entries of K⁻¹ for two separated points in the bulk, near the edge, at the edge: regimes I, II, III), the algebra of [BN] Section 4, and the
steepest-descent contours of Berggren–Borodin for single points. The proof below is given on top of these; it does not reprove them.

**Step 0, Lemma 4 (two points of the gas facet).** For X in the gas facet Λ_X has on A1 two maxima and two minima, which alternate. Let M(X) be the smaller maximum, m(X) the larger minimum,
gap(X) = M(X) − m(X) > 0; near a regular point of the facet boundary gap ≥ const·dist^{3/2} (fold). The ζ-contour at X can be taken as two loops through β, δ and the two maxima (Λ_X ≥ M(X)), the η-contour as two
loops through a, g and the two minima (Λ_X ≤ m(X)). Let x1 be at X1, y2 at X2, X1 ≠ X2. Then, with C independent of n,

    e^{n m(X1)} · |K⁻¹(x1,y2)| · e^{−n M(X2)} ≤ C e^{−n max(gap(X1), gap(X2))}.

*Proof.* The double integral is ≤ C e^{n(m(X2) − M(X1))}, which gives −gap(X1) − gap(X2). For the single integral there are two cases.
(a) The maxima of Λ_X1 and the minima of Λ_X2 interlace on A1. The four loops can be taken disjoint and the single integral is the whole-plane gas inverse: g_{x1,y2} over one loop crossing A0 where g has its zeros
and A1 at an arbitrary point u. By the maximum principle and Lemma 2 it is O(e^{n(Λ_X2 − Λ_X1)(u)}) for every u in A1. The set U = {u in A1: Λ_X1(u) < m(X1)} is one arc round the smaller minimum of Λ_X1 and lies
strictly between its two maxima. By interlacing U contains at most one of the minima of Λ_X2; take u the other one: Λ_X1(u) ≥ m(X1), Λ_X2(u) ≤ m(X2), so the total exponent is ≤ −gap(X2). The same argument with the
maxima of Λ_X1 gives −gap(X1).
(b) They do not interlace. Slide a crossing point on A1 from case (a) past its neighbour: the loop is cut at the new intersections, and what is left are paths from an intersection x through the zeros of g on A0 to σx.
At x, Λ_X2 − Λ_X1 ≤ m(X2) − M(X1), so Lemma 2 bounds them like the double integral. ∎
(ref3.py: in (a) no violation among all pairs of grid points for 12 weight sets. In (b) the loop integral alone would be too large for some pairs near different cusps, so the case distinction is needed; ref5.py: for three
such pairs, n = 50, 100, 200, the exact entry falls away from the loop value and stays below the bound claimed here.)

**Step 1, only faces next to the boundary of the facet matter.** Fix ρ > 0 and let F be the faces of the gas facet at distance ≥ n^{−2/3+1/100} from its boundary and ≥ ρ from its cusps. Take edge faces f_j in F at distance
n^{−2/3+1/100} from regular boundary points, and f in F. Let f, g in F and f_j, f_k be joined by two paths in F, f_j to f and f_k to g, at distance ≥ n^{−1/16} from each other. Then

    Cov'( h'(f) − h'(f_j), h'(g) − h'(f_k) ) = −Σ ± K(y1,x1)K(y2,x2) K_{A'}⁻¹(x1,y2) K_{A'}⁻¹(x2,y1)

over pairs of edges on the two paths. Write K_{A'}⁻¹ = K⁻¹ − R, R(x,y) = K⁻¹(x,w)K⁻¹(b,y)/K⁻¹(b,w), and expand.
* K⁻¹K⁻¹: this is the covariance in A, O(e^{−n^{1/200}}) by [BN] Lemma 3.8.
* RR: R has rank one, so R(x1,y2)R(x2,y1) = R(x1,y1)R(x2,y2), and |R(x_i,y_i)| ≤ C n e^{−n gap(X_i)}, because the contours for x_i and y_i run at the levels M(X_i) and m(X_i).
* K⁻¹R: |K⁻¹(x1,y2)R(x2,y1)| is the left side of Lemma 4 up to a factor Cn.
On F, n·gap ≥ const·n^{3/200}. So these covariances are O(e^{−n^{1/200}}) in total. Quadruples without such separated paths are a fraction O(n^{−1/16}) of all, and the covariances are bounded there, since |h' − h| ≤ 1 in the
coupling and the variances in A are bounded ([BN]). Averaging, (mean of h' over F) − (mean of h' over the edge faces f_j) − its expectation → 0 in L²(A'), and, all moments being bounded, in every L^p.
So the limiting moments of Z' (ρ → 0 after n → ∞) are those of the mean of h' over edge faces, i.e. averages of E' ∏(h'(f_i) − E'h'(f_i)) over edge faces a macroscopic distance apart.

*Correction.* Version 6ad63f6 claimed here that the coupling variable ξ = h' − h is constant on F, because E ξ(f) − E ξ(f') is exponentially small. That does not follow: the path P could separate f from f' in either
order with equal probability. Exact sampling (ref2.py) indicates that the claim itself is true (P enters a box at the centre with probability .40, .078, .015, .001, 0 at n = 8, 12, 16, 20, 24), but it is no longer used.

**Step 2, cuts.** Take m edge faces f_1..f_m as in Step 1, macroscopically apart, inside (p,1)×(r,1), and vertical cuts from them to the bottom side
which avoid cusps, tangency points, vertical tangents, and the points where the parameter of the arctic curve is s_b or s_w. In the frozen region at the end, the type of each edge on the cut is
deterministic with probability 1 − O(e^{−n^{c}}) in A, hence also in A' (P'(e) = P(e) ± R-diagonal, which is exponentially small there: the two real critical points of a frozen X give the levels, with a gap as in Lemma 4). Heights are polynomially bounded, so the cuts may be stopped at distance
n^{−2/3+1/100} beyond the arctic curve. All remaining edges are in regimes I, II, III.

**Step 3, one-point lemma.** On these cuts, with c_X = Λ_X(ζ_X), ζ_X the critical point in Σ+ (the double point of the nearest arctic position in regime III),

    |K⁻¹(x,w)| ≤ C n^{−1/2} e^{n(c_w − c_X)} α(X),   |K⁻¹(b,y)| ≤ C n^{−1/2} e^{n(c_X − c_b)} α(X),   α(X) = min( n^{−1/2}|Λ''_X(ζ_X)|^{−1/2}, n^{−1/3} ),

and in regime I both are given by Laplace's method at ζ_X, σζ_X and s_w (resp. s_b), with relative error O(n^{−1/2}).
*Proof.* As in Theorem B the double integral runs over (contour of X) × C_w. The region bounded by the X-contour contains s_w (resp. s_b), since the contour meets A0 only near the zeros of its integrand or, for
frozen X, near one real critical point between g and δ (choose the end of the cut on the matching side of the turning point). The single integrals are bounded as in Lemma 2 by the value of the exponent at the
intersections of the two contours. (Theorem B used a < s_b, s_w < β here; before the crossing s_b may exceed β and s_w may be below a. For K⁻¹(b,y) start with C_b crossing A0 at a point of (a,β) and slide it to s_b.
Since ω has no ζ-pole at β for b on the top side, and the crossing stays inside the region bounded by the X-contour, which contains [a+,g−], neither the double integral nor the single integrals, written as paths from
the intersections to a or δ, change. Symmetrically for K⁻¹(x,w) and a.) These stay away from s_w (resp. s_b), because the cut avoids the arctic point with that parameter; there Λ_w < c_w − κ (resp. Λ_b > c_b + κ), so they are smaller by a
factor e^{−κn}. In the double integral 1/E(ζ,η) is smooth near the pair of saddles, for the same reason. The integral at the fixed simple saddle gives n^{−1/2}. What is left is a one-variable
integral of e^{±nΛ_X} with a smooth amplitude: two simple saddles merging at a fold. The uniform method of Chester–Friedman–Ursell reduces it to Airy functions, which gives α(X) and, where
n|Λ''|³ ≥ c n^{1/2} (regime I), Laplace's formula with relative error O((n|Λ''|³)^{−1}). ∎

**Step 4, summation.** By the Schur complement, K_{A'}⁻¹(x,y) = K⁻¹(x,y) − K⁻¹(x,w)K⁻¹(b,y)/K⁻¹(b,w). By (i) and Step 3 the last term is at most C e^{n(c_Y − c_X)} α(X)α(Y); by [BN] Lemmas 3.4, 3.6, 3.7 so is
the first, for points on different cuts. So

    E' ∏(h'(f_i) − E'h'(f_i)) = Σ over permutations without fixed points and over edges of cyclic products of entries of K_{A'}⁻¹,

each product is at most C ∏ α(X_i)², and Σ_{cut} α² ≤ C: near the arctic curve α² ≤ C/(n·dist^{1/2}), which is integrable, and regime III contributes O(n^{1/3+1/100}·n^{−2/3}) = o(1). Parts of the cuts within ε of
the arctic curve contribute O(ε^{1/2}), uniformly in n. On the rest all points are in regime I, and the entries of K_{A'}⁻¹ have the leading form of [BN] Lemma 3.4 with S_z(ζ,η) replaced by

    S_z(ζ,η) − S_z(ζ,s_w)S_z(s_b,η)/S_z(s_b,s_w) = S_{z'}(ζ,η) c(ζ)/c(η),    c(x) = E(x,s_b)/E(x,s_w)      (Fay's identity in genus one; checked to 5e-15).

As in [BN], products with mismatched saddles at some point oscillate and sum to o(1); in the others ζ and η at each point are the same saddle, so the factors c cancel round every cycle. What remains is a Riemann sum
for the right-hand side of [BN] Theorem 3.1 with z' in place of z. The algebra of [BN] Section 4 holds for every real argument of the theta function and gives the moments of the discrete Gaussian with z'.
With Step 1, and [BN]'s identification of these limits for A with the moments of the discrete component, this proves (ii). ∎

At tangency s_w = s_b the shift is 0, matching Theorem B. The gas/liquid position of f plays no role in the shift: it is the distance on the outer oval between the two critical points.

## Lemma 5 (removing the rectangle) and extensions
**Lemma 5.** Let X lie in the liquid region or a gas facet, or in a frozen region near a regular arctic point, at positive distance from the top and left sides. Use the contours above: the η-region N meets A0 in an arc containing β,
the ζ-region N' in an arc containing a. If s_b is in N, then K⁻¹(b,y) is a double integral plus single integrals over paths from intersections x of the two contours to an angle where g_{b,y} has no pole, and their conjugates.
So its exponent is at most (level of the η-contour) − c_b. If s_w is in N', the same holds for K⁻¹(x,w) with c_w − (level of the ζ-contour). No condition X1 > p or Y > r is needed.
*Proof for b.* Choose N so that a is not in N (its contour leaves A0 just to the right of a); otherwise the residue at a would be counted twice. Let C_b first cross A0 at a point s0 of N in (a,β). If the exact exponent of g_{b,y} at a is ≥ 0, this is the argument of Theorem B (paths to a or δ). If it is negative, a and β are poles and the formula contains
−(1/2πi)∮_a g_{b,y}. Around a one can use C_b itself (a is the only pole inside), and subtracting the arc of C_b in N leaves the paths from x to δ; now H = −∞ at the neighbours g and δ. In both cases δ is available
(its coefficient is Y > 0), so the estimate is uniform as X crosses the line X1 = p; there the integer exponent at a is what decides which case applies. Finally slide the crossing point from s0 to s_b inside N: ω has no
ζ-pole at β. The proof for w is the mirror image (coefficient of g: X1 > 0). ∎
In the liquid region and in gas facets the contours end near the angles, so N contains [a+,g−] and N' contains [δ+,β−] on A0, hence s_b and s_w always. At the frozen end of a cut to the bottom side choose the end on the side of
the turning point where the double critical point lies in (g,δ); then the same is true.

**Theorem B, extended.** If s_b < s_w, the conclusion of Theorem B holds for every f in the liquid region or in a gas facet, wherever it lies relative to b and w. (Take a cut through the liquid region to the bottom side.)
**Theorem C(ii), extended.** The assumption that part of the boundary of the facet lies in (p,1)×(r,1) can be dropped.

**Theorem D (several dents).** Let b_1..b_k be black dents on the top side and w_1..w_k white dents on the left side, at distinct fixed positions, with every s_{w_j} < every s_{b_i}. Then (i) and (ii) of Theorem C hold with

    z' = z + Σ_j s_{w_j} − Σ_i s_{b_i}.

*Proof.* Lemma 1 for k pairs: in M ∪ M' every path starting at a dent b_i leaves it by an edge of M, so it reaches white vertices by M-edges and can only end at a white dent. There are k disjoint paths, and
|h' − h| ≤ k in the coupling. Next, Z(A')/Z(A) = |det K⁻¹(b_i,w_j)|. By Theorem C(i) its entries are, up to row and column factors, S_z(s_{b_i}, s_{w_j})(1+o(1)). Fay's identity for k points gives
det S_z(s_{b_i}, s_{w_j}) = [θ(z')/θ(z)] ∏_{i<j} E(s_{b_i},s_{b_j})E(s_{w_j},s_{w_i}) / ∏_{i,j} E(s_{b_i},s_{w_j}) up to sign, which is not 0. So the matrix is invertible uniformly in n, the correction to K⁻¹ has rank k with the
same bounds as before (in Step 1 bound R(x1,y2)R(x2,y1) entrywise by the levels), and the kernel S_z becomes S_{z'}(ζ,η)∏_i c_i(ζ)/c_i(η). ∎

**Theorem E (mixed dents).** Let b_1..b_k be on the top side and w_1..w_k on the left side at distinct fixed positions, no pair tangent. Put r_ij = r(b_i,w_j) > 0 (Theorem A) if s_{b_i} < s_{w_j}, and call such a pair
crossed. Assume that exactly one set M* of disjoint crossed pairs maximises Σ_{M} r_ij. Then the dents in M* have no effect on the discrete component in the limit; Theorem C(ii) holds with z' = z + Σ s_w − Σ s_b over the
dents not in M*.
*Proof.* Normalise T_ij = e^{−n(c_{w_j} − c_{b_i})} K⁻¹(b_i,w_j). By Theorems A and C(i), T_ij ≍ n^{−1/2}e^{n r_ij} for crossed pairs, and T_ij = O(1/n) with leading part S_z(s_{b_i},s_{w_j})·(row and column factors)/n otherwise.
Two dents outside M* are never crossed with each other (the pair could be added to M*), so D and its Fay determinant apply to them. In the expansion of det T the terms containing M* dominate exponentially, and their sum is
∏_{M*} T_ij times the determinant over the remaining dents, which is non-zero by Theorem D: det T ≠ 0. The correction to K⁻¹ is Σ_{i,j} (T⁻¹)_{ji} times normalised one-point factors for w_j and b_i. (T⁻¹)_{ji} is a cofactor over
det T. If b_i or w_j belongs to M*, every matching avoiding both has total strictly below the maximum, by uniqueness, so this entry is exponentially small. For b_i, w_j both outside M* it converges, after scaling, to the
inverse of the matrix over the remaining dents. So the kernel is, up to exponentially small terms, the one of Theorem D for the remaining dents. ∎

**Theorem F (tangency).** Let the positions of b and w depend on n with s_b − s_w → 0 (exact tangency included). Then
(i) K⁻¹(b,w) = J · ½ erfc(∓√(nr)) (1 + O(n^{−1/2} + |s_b − s_w|)), upper sign for s_b < s_w, lower sign for s_b > s_w; J is then defined by its saddle u*. At tangency K⁻¹(b,w)/J → ½.
(ii) For s_b − s_w = O(n^{−1/2}) and f in the liquid region or a gas facet, the law of the height at f in A' is within O(n^{−1/2}) in total variation of that in A.
*Proof.* (i) Away from the common saddle the integrand is exponentially small. Near it use parallel vertical contours, the η-line to the left of the ζ-line. With α = |Λ_b''|/2, β' = Λ_w''/2 and δ = √n(s_b − s_w) one gets a positive
constant times n^{−1/2}e^{n(c_w−c_b)} ∬ e^{−αx²−β'y²}(δ + i(x−y))⁻¹ dx dy = const·∫_0^∞ e^{−δt − t²(1/4α + 1/4β')} dt, continued analytically to δ ≤ 0, where it picks up the pole. This is erfc in δ, positive for every δ, and the exponent
δ²αβ'/(α+β') equals nr to leading order. For δ → −∞ it tends to J, which fixes the constant.
(ii) By (i), |K⁻¹(b,w)| ≥ c n^{−1/2}e^{n(c_w−c_b)}: a factor √n more than before the crossing. The one-point bounds (Step 3, Lemma 5) are unaffected, since their second saddle is far from s_b, s_w. So the sum (*) for q(f) is
O(n^{−1/2}) Σ_{cut} α² = O(n^{−1/2}), and Lemma 1 gives the claim. ∎
So the shift s_w − s_b goes to 0 continuously at tangency, and Theorems B, C, F cover all positions of one pair of dents at fixed distance from the corner.

## Remark: any genus, several angles per family, and a sharper finite-n statement
Genus one is used only through: (1) Sigma_+ is planar, so folded paths with interlacing ends meet; (2) the critical-point count; (3) Fay's identity. For an M-curve of genus g and N poles there are N+2g-2 critical points: at least two on
each inner oval and one between neighbouring angles of the same family. This leaves exactly one for L_b, one for L_w and two for h, as in genus one. So Theorems A-F hold for every genus g >= 1 and any number of angles per family, with
z in R^g, the Abel map A in place of the coordinate u, and shift A(s_w) - A(s_b).
## Theorem G (two-periodic weights; no input from [BN], no estimate near the arctic curve)
Let the angles be 0,1/4,1/2,3/4, f the central face, one pair of dents before tangency, p,r != 1/2. For complex |l| <= l0 (independent of n):
E' e^{l h'(f)} / E e^{l h(f)} = e^{l k0} I(l)/I(0) (1+O(e^{-kappa n})), I(l) = the double integral of K^-1(b,w) with theta(z+eta-zeta)/theta(z) replaced by T_l(z+eta-zeta)/T_l(z), T_l(v) = sum_k exp(l k - pi (k+v)^2/T).
So all cumulants of the central height change by the difference of the cumulants of the discrete Gaussians with shifts z+s_w-s_b and z, up to O(1/n) (and an integer in the mean).
*Idea.* K_l: weights e^{+-l} on the vertical axis below f. Approximate inverse P: the exact formula with the twisted theta function, zeta round a on the left half of the diamond, round g on the right half. K_l P = 1 except next to the
axis, where the mismatch is (e^l - 1) times the integral of zeta over the loop Re = -1/4 (above f) or Re = 1/4 (below f). By symmetry the action at (1/2,y) equals that at the centre on Re = 0, 1/2 for EVERY y, and is <= -M there; it is
>= M on the zeta loops. So the errors are e^{-2Mn}, except for a term near f that decays with the lattice distance and is O(l). (This includes the whole row of the white vertex next to f, which has one twisted and one untwisted edge.) Hence |l| small. The path from s_b to delta is kept in the left half by reflection (L_b is larger there if p < 1/2).
Full proof: Section 8 of the paper draft (not in this repo yet).

## Limits
* Dents at fixed macroscopic distance from the corner. Several dents: ties between optimal matchings, and tangent pairs inside a larger family, are not treated.
* Theorem C(ii) uses the lemmas of Berggren–Nicoletti as a black box and needs their assumptions on the weights.
* Dents on the bottom and right sides are not written (same argument at each corner).
* Lemma 1 holds for the hexagon too. The bounds used for Theorems A and B do not, since the finite-size kernel there is not explicit.
