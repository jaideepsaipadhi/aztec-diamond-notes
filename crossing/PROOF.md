# Two boundary dents on the periodic Aztec diamond: the crossing theorem

**Status.** Written argument, numerically checked, not refereed. Input taken from the literature: the exact inverse Kasteleyn formula
(Boutillier–de Tilière; Berggren–Borodin–George arXiv 2605.03896, eq. (4.5)). No search has been made for an earlier version of the theorem.

## Setting
Σ = C/(Z+iTZ), outer oval A0 = R/Z, inner oval A1 = {Im u = T/2}, Σ+ the annulus between them, σ = complex conjugation.
E(x,u) = θ1(u−x)/θ1'(0), θ = θ3. Fock weights with angles a < β < g < δ < a+1 on A0 and t real (quarter-spaced angles: the two-periodic
Aztec diamond). Size n, vertices as in `fock.py`. Dents: a black vertex b on the top side at distance 2np from the top-left corner, a white vertex
w on the left side at distance 2nr from it, 0 < p, r < 1 fixed. A = Aztec diamond, A' = A minus {b,w}; |K⁻¹(b,w)| = Z(A')/Z(A).

    Λ_b = p log|E(a,·)| + (1−p) log|E(g,·)| − log|E(δ,·)|
    Λ_w = log|E(g,·)| − r log|E(β,·)| − (1−r) log|E(δ,·)|,      h = Λ_w − Λ_b.

The coefficients in each sum add to 0 and the angles are real, so Λ_b, Λ_w, h are single-valued harmonic functions on Σ off the angles, σ-invariant.

**Critical points.** Each is the real part of a form with 3 (for h: 4) simple poles, so it has 3 (4) zeros. At least two lie on A1 (max and min there).
* Λ_b → −∞ at both ends of (a,g): the remaining zero s_b is there, the maximum of Λ_b on (a,g).
* Λ_w → +∞ at both ends of (δ−1,β): the remaining zero s_w is there, the minimum of Λ_w on (δ−1,β).
* h → +∞ at a, β and −∞ at g, δ: one zero u* in (a,β), the minimum there; one zero v* in (g,δ), the maximum there.
Put c_b = Λ_b(s_b), c_w = Λ_w(s_w), J = −(1/2πi)∮_a g_{b,w}, where g_{b,w} = O(1)·exp n(h + i·conjugate) is the whole-plane one-form.

## Theorem
Assume (H): h(v*) < h(u*).
1. If s_b < s_w then K⁻¹(b,w) = J (1 + O(√n e^{−n r0})), J ≍ n^{−1/2} e^{n h(u*)}, with r0 = min( r, h(u*) − h(v*) ) and
   **r = [Λ_b(s_b) − Λ_b(u*)] + [Λ_w(u*) − Λ_w(s_w)] > 0**.
2. If s_w < s_b and both lie in (a,β), then K⁻¹(b,w) = O(e^{n max(c_w − c_b, h(v*))}), exponentially smaller than J.
(H) holds automatically for quarter-spaced angles.

J depends only on the weights and on b, w, not on the rest of the domain: past the crossing Z(A')/Z(A) is a local quantity.

## Proof
**Step 0, exact formula.** K⁻¹(b,w) = −∬ ω_{b,w}(ζ,η) + J, ζ on a small circle round a, η on a small disjoint circle round β. Here
|ω| ≤ C |E(ζ,η)|⁻¹ exp n(Λ_w(η) − Λ_b(ζ)) away from the angles, C independent of n: the denominator θ(−t+D) has a real argument, so it is bounded below.
In ζ the poles are a, g; in η they are β, δ; besides these only the diagonal ζ = η.

**Step 1, dominance is automatic.** u* lies in (a,β), which is contained in both (a,g) and (δ−1,β). So Λ_b(u*) ≤ c_b and Λ_w(u*) ≥ c_w, with both equalities only
if s_b = u* = s_w. Hence c_w − c_b < h(u*), i.e. r > 0.

**Step 2, contours.** Let Ω = {Λ_b > c_b}. By the maximum principle every component of Ω contains a point where Λ_b = +∞, and δ is the only one, so Ω is connected.
Near s_b, Ω has two sectors, exchanged by σ. Join s_b to δ inside Ω and fold the path into Σ+ by σ (Ω is σ-invariant): this gives p_b ⊂ Σ+ from s_b to δ with
Λ_b ≥ c_b. In the same way {Λ_w < c_w} is connected, g being the only point where Λ_w = −∞, which gives p_w ⊂ Σ+ from s_w to g with Λ_w ≤ c_w.
Put C_b = p_b − σp_b, C_w = p_w − σp_w. The part of A0 cut off by C_b contains the ζ-pole a and not g; that cut off by C_w contains the η-pole β and not δ.
So the circles deform to C_b, C_w. A path in the annulus is fixed only up to loops ℓ round A1; these change C by ℓ − σℓ, which is null-homologous.
On C_b × C_w, |ω| ≤ C|E|⁻¹ e^{n(c_w − c_b)}, and 1/|ζ−η| is integrable at transversal crossings, so the double integral is O(e^{n(c_w − c_b)}).

**Step 3, residues.** Deforming across ζ = η adds ∫ g_{b,w} over the arcs of C_b lying inside the region cut off by C_w.
The endpoints of p_b, p_w on A0 are s_b, δ and s_w, g.
* s_b < s_w: the pairs do not interlace, so p_b begins and ends outside the region of p_w and the extra arcs run from p_w to p_w. Total: J + (extra arcs).
* s_w < s_b: the pairs interlace. Combining J with the arc through s_b leaves arcs from C_b ∩ C_w through δ to the conjugate point, plus extra arcs. No closed loop
  separating a from β remains.
At an endpoint x of any such arc, h(x) ≤ c_w − c_b. By the maximum principle the component of {h < h(x)} at x contains g or δ. So x is joined to g or δ inside
{h ≤ c_w − c_b}, and g, δ are joined along A0 with h ≤ h(v*). Replacing an arc by such a path changes it by loops round A1, which cancel against their conjugates.
Hence every arc contributes O(e^{n max(c_w − c_b, h(v*))}).

**Step 4, the leading term.** Near u*, {h < h(u*)} has a sector in Σ+; its component contains g or δ, which gives a path from u* to g or δ below h(u*). With its conjugate
it separates a from β, so it computes ∮_a up to sign. u* is a simple zero, and the prefactor θ(t+u+d(w))θ(−t+u−d(b)) is a product of θ3 at real points, hence
positive and bounded below. Laplace's method gives J ≍ n^{−1/2} e^{n h(u*)}, non-zero. With steps 1–3 this proves both parts.

**(H) for quarter-spaced angles.** u → u+1/2 exchanges a with g and β with δ, so h(u+1/2) = −h(u) and h(v*) = −h(u*). On (0,1/4), |θ1| is larger at the farther angle, so
|E(g,u)| > |E(a,u)| and |E(δ,u)| > |E(β,u)|, giving h > 0 on (0,1/4). So h(u*) > 0 > h(v*). ∎

## What this does and does not give for the bubble height
Exactly, K_{A'}⁻¹(x,y) = K⁻¹(x,y) − K⁻¹(x,w)K⁻¹(b,y)/K⁻¹(b,w). Moments of the bubble height along a path of faces are finite sums of cyclic products of such entries.
If, along some path from the boundary to the bubble, the last term is O(e^{−cn}) relative to polynomially bounded gauge-fixed entries, all moments in A' and A differ by O(e^{−c'n}):
the dents leave the discrete Gaussian unchanged. That uniform bound (of the kind proved by Berggren–Nicoletti for A) has NOT been proved here. Numerically
(`hp.out`) the θ-dependence of the ratio does decay at rate r.

## Gaps and limits
* (H) can fail for unsymmetric angles (11 of 700 random cases); it is used only for extra arcs in step 3 and may be removable.
* One angle per strand family. Several angles per family should work the same way with intervals for points; not written.
* p, r fixed in (0,1). Aztec diamond only: for the hexagon the finite-size kernel involves matrix orthogonal polynomials, and the crossing rule there is still numerical.
