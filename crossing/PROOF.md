# Two boundary dents on the periodic Aztec diamond: crossing theorem and bubble height

**Status.** Written argument, numerically checked, not refereed.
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

**(ii) Bubble height (derived, NOT fully proved).** The discrete Gaussian of A' has the same scale as that of A, and its shift moves by exactly s_w − s_b:
P(k) ∝ e^{−π(k+z)²/T} becomes P(k) ∝ e^{−π(k+z')²/T}.
*Derivation.* Doing the integrals at s_w and s_b in K⁻¹(x,w), K⁻¹(b,y), the entries of K_{A'}⁻¹ have to leading order the same double-integral form as those of A, with S_z(ζ,η) replaced by
S_z(ζ,η) − S_z(ζ,s_w)S_z(s_b,η)/S_z(s_b,s_w). By Fay's identity (genus one, checked to 5e-15) this equals S_{z'}(ζ,η) c(ζ)/c(η), c(x) = E(x,s_b)/E(x,s_w). The factor c(ζ)/c(η) cancels in cyclic
products, so all centred moments are those of Berggren–Nicoletti (arXiv 2502.07241, Theorem 1.2) with z' for z, and these determine the shift modulo 1.
*Missing.* Their estimates near the arctic curve and for nearby points, redone for the entries of A'.

At tangency s_w = s_b the shift is 0, matching Theorem B. The gas/liquid position of f plays no role in the shift: it is the distance on the outer oval between the two critical points.

## Limits
* One angle per strand family; several angles per family should work with intervals for points, not written.
* f in (p,1)×(r,1); dents at fixed macroscopic distance from the corner; the crossing point s_b = s_w itself is not treated.
* Before the crossing P goes round the bubble with positive probability; the shift is Theorem C, with (ii) resting on estimates not redone here.
* Lemma 1 holds for the hexagon too. The bounds used for Theorems A and B do not, since the finite-size kernel there is not explicit.
