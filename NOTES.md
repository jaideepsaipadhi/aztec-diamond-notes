# Doubly periodic Aztec diamond: the Section 4.6 period, and the discrete component

Jaideep Sai Padhi — notes for M. Nicoletti, September 2026

> **Correction, 30 September 2026.** An earlier version of these notes reported a
> factor of 2 between Theorem 1.2 and the dimer model. That was wrong. The factor
> was an artifact of the observable I measured — the height at a *single* face of
> the gas facet rather than a spatial average over it — and Theorem 1.2 is correct
> as stated. §3.3 is kept as a record of the error, since what went wrong there is
> instructive; §3.6 has the corrected measurement. The period discrepancy in §2 is
> unaffected and now rests on a fourth, independent route.

Everything below refers to Berggren–Nicoletti, *Geometry of the doubly periodic
Aztec dimer model* (arXiv:2502.07241), cited as [BN].

---

## 1. Summary

1. **The period `B` in Section 4.6.** For the genus-1 example at `a = 0.7` I get
   `B = 0.772737661704 i`, against `0.521828 i` in the text. Five independent
   routes now agree, two of which use no elliptic function theory at all, and one
   of which (§3.6) makes no reference to the spectral curve whatsoever.

2. **Theorem 1.2 and Remark 4.18 confirmed, at genus 1.** Measured through a
   spatial average over the gas facet, the discrete component is a discrete
   Gaussian of scale `B` with shift `e = 1/4`, matching Corollary 4.17 to 0.03σ
   on the discriminating ratio. The four alignments of Remark 4.18 give measured
   shifts `{1/4, 3/4, 1/2, 0}`. **This supersedes the factor-of-2 claim** in the
   first version of these notes, which came from a bad observable (§3.3).

3. **Theorem 1.2 confirmed at genus 3**, including the off-diagonal entries of
   the period matrix, which have no genus-1 analogue (§5). Twelve atoms spanning
   three decades of probability, `χ² = 3.8` on 7 dof, with only the shift vector
   fitted; a period matrix from different weights is rejected by
   `Δ(−log L) = 208`.

4. **A validated limit-shape pipeline** from Schottky data through the amoeba
   and Ronkin function to a variational limit shape, checked against sampling
   at `8 × 10⁻⁴`.

5. **The quasi-periodic dependence on `N`, demonstrated (§6).** The shift
   velocity `v` of equation (19) is identified as `−2 u(0₊)`, computed from the
   spectral curve at 40 digits, and found to agree with an independent
   Monte-Carlo measurement: all three components of configuration A
   (`χ² = 2.6` on 3 dof) and both labelling-invariant channels of configuration
   C. Its continued fraction has only ordinary partial quotients, so `v` is
   irrational and the orbit never closes. The genus-1 case is 4-torsion —
   `v = 1/4` to 22 digits — which is why §4.6 of the paper, the one worked
   example, is periodic and shows none of this. The measurement requires an
   `n`-parity term that pure linear advance omits (§6.1); without it the
   residuals are not noise but a near-perfect alternation, `ρ = −0.997`.

Findings 1 and 2 are independent of each other: 2 does not rest on 1, and 1 does
not rest on 2. Finding 5 rests on the genus-3 machinery of 3.

---

## 2. The period

The spectral curve of (101) is `y² = z(z + a²)(z + a⁻²)`, with branch points
`0, −a², −a⁻², ∞`. The discriminant of (101) read as a quadratic in `w` is

    4(C + 4)(z + a²)(z + a⁻²) / z,      C = 4 + 4a² + 4a⁻²

verified symbolically. (This differs from `z(z+a²)(z+a⁻²)` by `z²`, a square, so
the curve, branch points and periods are the same.)

I used Section 4.6's own conventions throughout: the `A` cycle is the compact
oval over `[−a⁻², −a²]`, the normalisation is `c = 2∫` over that segment, the `B`
cycle is the loop around the cut `[−a², 0]` for `a < 1`, and the one-form is
(106).

At `a = 0.7`:

| route | value |
|---|---|
| Legendre `K′/K` with `k² = 1 − a⁴` | 0.772737661704 |
| direct quadrature of both real periods | 0.772737661704 |
| AGM | 0.772737661704 |
| Schottky theta series (nome inversion) | 0.772737661704 |

The first three are the same theory computed three ways; the fourth is
independent of it. Agreement is to 31 decimal places between the elliptic and
theta routes.

Two possibilities I checked and excluded:

* **Cycle interchange.** Swapping `A` and `B` gives `1.29410 i = 1/0.772738`,
  the modular inversion — not `0.521828 i`.
* **A different `a`.** Solving `B(â) = 0.521828 i` gives `â = 0.4418509`, i.e.
  `â⁴ = 0.0381` against `0.2401`. I could not find a reparametrisation of
  `a = 0.7` producing it.

Code: `period_g1.py`, `schottky_theta.py`. Notes: `period_g1_notes.md`.

---

## 3. The dimer measurement at genus 1

### 3.1 Method

The height difference between the gas facet and the frozen boundary is a signed
count of dimers crossing a dual path, so its characteristic function is a ratio
of Kasteleyn determinants:

    E[e^{iθΔh}] = det K(θ) / det K(0)

with the crossed edges' entries multiplied by `exp(−4iθ s_e)`. An FFT over `θ`
gives the **exact** pmf — no Monte Carlo error. `K(θ)` is a low-rank update of
`K(0)`, so by the matrix determinant lemma the ratio is an `r × r` determinant
with `r` the path length, from one sparse LU plus `r` solves.

Weights are Johansson's (7.2) (arXiv:1704.06035), validated against brute-force
enumeration: `|det K|` equals the weighted matching sum at `a = 1.0, 0.7, 0.5`,
and at `n = 4` the 1024 tilings carry 5 distinct weights (64/256/384/256/64).

### 3.2 Result

> Superseded by §3.6. The distribution below is that of the **single-face**
> observable, which is the discrete component convolved with the local gas
> fluctuation. The table is reproducible and the entries are correct for what
> they measure; they are simply not the discrete component. The agreement of the
> last column is genuine and is why `b(a)` was confirmed to 6–7 digits — that
> part survives.

Writing `r = P(±1)/P(0)` for the resulting distribution — which is symmetric —
and inverting `−π/(2 ln r)`:

| a | r (n = 48) | −π/(2 ln r) | K′/K, k² = 1−a⁴ |
|---|---|---|---|
| 0.3 | 0.022545734 | 0.4142167 | 0.4142168 |
| 0.4 | 0.040259422 | 0.4889774 | 0.4889778 |
| 0.5 | 0.063502620 | 0.5698157 | 0.5698411 |
| 0.6 | 0.092936249 | 0.6611537 | 0.6617511 |
| 0.7 | 0.128715886 | 0.7661869 | 0.7727377 |
| 0.8 | 0.167145895 | 0.8780852 | 0.9200278 |

Seven digits at `a = 0.3`, six at `a = 0.4`, degrading at larger `a` in step with
the narrowing gas facet: the facet half-width is roughly `n/6` at `a = 0.5` but
about `n/24` at `a = 0.7`, so `n = 48` is far less converged there. The trend is
consistent in `n` — at `a = 0.7` the inverted value runs 0.743, 0.766, 0.769 for
`n = 24, 48, 60`.

For comparison, `B = 0.521828 i` predicts `r = 0.049283` at `a = 0.7` against
`0.128716` measured. The same convention maps both candidates, so that gap is
not a convention artifact.

### 3.3 The factor of 2 — what went wrong

**This section is retracted. It is kept because the way it failed is the useful
part.** The corrected measurement is §3.6.

What §3.2 and §3.4 measured was the height at a **single face** of the gas facet,
relative to the frozen boundary. That is not the discrete component. It is the
discrete component *plus the local gas fluctuation at that face*, and in this
model the local fluctuation is a near-symmetric displacement of one face by one
unit, with mass roughly 0.05 at `a = 0.5` and 0.11 at `a = 0.7` on each side.

That contamination does two things at once. It fills in the `P(−1)` atom, which
the true discrete component essentially does not have at `e = 1/4`, and it
inflates `P(+1)`. The resulting three-atom distribution is very nearly
symmetric — and a symmetric discrete Gaussian with the observed neighbour ratio
has scale `2b`. Hence the factor of 2, at every parameter value, to six digits.

The measured numbers were right; the observable was wrong. Concretely, at
`a = 0.7`, `n = 192`:

| | single face (old) | spatial average (§3.6) | Cor. 4.17, `e = 1/4` |
|---|---|---|---|
| `P(+1)/P(0)` | 0.1229 | 0.12728 ± 0.00461 | 0.130972 |
| `P(−1)/P(0)` | 0.1323 | 0.00226 ± 0.00065 | 0.002247 |

`P(−1)/P(0)` is the whole story: the single-face observable overstates it by a
factor of 58, and the symmetry that produced it is exactly what the local
fluctuation manufactures.

**Why the checks in the original §3.3 did not catch it.** Each exclusion was
correct as far as it went — the Gaussian convention in (28) really has no ½, the
atom index really is `n`, the height normalisation really is as claimed, and the
scale really did come out `2b` on both sublattices and by two independent
computational routes. What none of them tested was whether the *quantity being
measured* was the discrete component. The determinant route and the sampling
route agreed with each other because they share the observable, not because the
observable was right. Two methods agreeing is not independence when they compute
the same wrong thing.

The `A`-cycle normalisation suggested at the end of the original section as a
possible source was also wrong, and separately: §2.3 of [BN] states that the `A`
cycles are the compact ovals and the normalisation is the full loop integral,
which is what was used here.

Code as it was: `conditioned.py`, `lowrank.py`, `ndep.py`, `twoperiodic.py`.

### 3.4 The same measurement by sampling, at n = 192

The determinant method is capped at `n ≈ 60` (§3.5), which is why the small-`a`
rows above carry the argument. But the discrete component does not actually
require a determinant: it is a signed count of matching edges crossing the dual
path, so it can be read off a sampled configuration directly. Sampling involves
no matrix and has no conditioning problem.

Sampling the two-periodic model at `a = 0.7` with generalised shuffling
(Janvresse–de la Rue–Velenik) at `n = 192` — three times the determinant
ceiling — with 6000 samples gives atoms at

    -49: 0.10383     -48: 0.78517     -47: 0.11067

so `r = 0.13659 ± 0.0036`, against `0.130972` predicted. That is 1.6σ.
Inverting, `b = 0.789 ± 0.010` against `K′/K = 0.772738`, also 1.6σ.

The same measurement across the family, at `n = 96` with 4000 samples each:

| a | r (sampled) | predicted | dev | b inverted | K′/K |
|---|---|---|---|---|---|
| 0.4 | 0.03996 ± 0.00229 | 0.04026 | 0.1σ | 0.4878 ± 0.0087 | 0.488978 |
| 0.5 | 0.06322 ± 0.00292 | 0.06351 | 0.1σ | 0.5689 ± 0.0095 | 0.569841 |
| 0.6 | 0.09084 ± 0.00357 | 0.09314 | 0.6σ | 0.6549 ± 0.0107 | 0.661751 |
| 0.7 | 0.13659 ± 0.00360 | 0.130972 | 1.6σ | 0.789 ± 0.010 | 0.772738 |

So `a = 0.7` is measured directly rather than carried by the functional form.
The two methods are complementary: determinants give exact distributions with no
statistical error but a hard size ceiling; sampling has statistical error but no
ceiling. They agree at the disputed parameter.

The determinant and sampling measurements share the weights, the height
convention and the dual path, but nothing else — one inverts a Kasteleyn matrix,
the other runs a shuffling algorithm. Both give scale `2b`, which showed that the
factor of 2 was not an artifact of the determinant machinery.

**It was an artifact of the dual path**, i.e. of the observable both methods
share. That is the point made in §3.3: agreement between two methods computing
the same quantity says nothing about whether the quantity is the right one. The
part of this subsection that survives is the engineering — sampling removes the
`n ≈ 60` conditioning ceiling entirely, and §3.6 is built on it.

Cost at `n = 192` on one core: 91 s to build the shuffling levels (one-time per
size and weight set) and 32 ms per sample; at `n = 96` the whole measurement
above takes about 30 s per value of `a`.

Code: `vecshuffle.py`, `genshuffle.py`, `conditioned.py` (for the dual path).

### 3.5 Limits

The determinant method is capped at `n ≈ 60`. `cond(K) ≈ 10^{0.252 n}` —
confirmed by direct SVD (`3.3×10⁴, 8.7×10⁶, 2.5×10⁹, 7.2×10¹¹` at
`n = 16, 24, 32, 40`, with `σ_max` pinned at 2.4 and `σ_min` collapsing). The
cause is the frozen corners, whose deterministic matchings create
near-degeneracies. Extended precision does not help: the error is upstream, in
the double-precision sparse solves.

This is why the `a = 0.3–0.5` rows are the most precise. It is no longer the
reason `a = 0.7` is believed, though — §3.4 measures that point directly by
sampling at `n = 192`, where no conditioning issue arises. There is also a partial implementation of the Chhita–Johansson contour formula
(arXiv:1410.2385, with the definitions as given in Bain arXiv:2204.06378) in
`code/exactinv.py`, which would remove the ceiling analytically — it reproduces
the matrix inverse to `10⁻¹⁴` near the centre at cost independent of `n` — but
it still has a systematic error away from the centre that I have not resolved.
Since §3.4 removes the ceiling by sampling instead, nothing here depends on it.

### 3.6 The spatial average — the corrected measurement

M. Nicoletti's diagnosis (September 2026): *"You need the spatial average to get
the right distribution."* That is exactly right.

The discrete component is a **rigid shift of the entire gas facet**, so it
survives spatial averaging; the local gas fluctuation is not, and averages away.
The observable is therefore

    Zbar(R) = (1/|S_R|) Σ_{f ∈ S_R} h(f) − h(root),
    S_R = { faces (x,y) : |x+½| ≤ R, |y+½| ≤ R }

with `h` the height on faces. The facet height moves in steps of 4 raw Thurston
units, so the discrete component in the paper's normalisation is `Zbar/4`.

**Cost.** A per-sample BFS over `(2n)²` faces would dominate everything, and is
not needed: the face topology and step signs are fixed, only the matching varies.
Fixing a BFS tree of faces rooted at a frozen corner, `h(f)` is the sum along its
tree path of `s_e(1 − 4M_e)`; summing over `f ∈ S`, each tree edge appears with
multiplicity `cnt[f]` = the number of faces of `S` below it, so

    Σ_{f∈S} h(f) = A − 4 (coef · M),   coef[e_f] = cnt[f]·s_f

— one dot product per sample, the same cost as the single-face observable. The
whole `R`-sweep is one extra coefficient vector per `R`. Checked against a direct
BFS height on every run.

**The separation is visible in the data.** From `R = 2` to `R = 24` the pmf is
identical to five digits while the off-lattice residual falls like `1/R`: the
`±1`, `±2` noise atoms vanish (0.041 → 0.0007 at `a = 0.5`) while the `±4` atom
does not move (0.056 → 0.063). That atom is the discrete component.

**Result at `a = 0.7`,** with `n = 96` and `n = 192` agreeing:

| | measured | Cor. 4.17, `e = 1/4` | symmetric, scale `2b` |
|---|---|---|---|
| `P(+1)/P(0)` | 0.12728 ± 0.00461 | 0.130972 ✓ | 0.130972 |
| `P(−1)/P(0)` | 0.00226 ± 0.00065 | 0.002247 ✓ (0.03σ) | 0.131 ✗ |

At `a = 0.7` the `+1` ratio cannot discriminate — both readings predict 0.131.
`P(−1)/P(0)` can, by a factor of 58, and it lands on the prediction to 3%.
Convergence in `R` is clean: 0.141 → 0.021 → 0.0054 → 0.0033 → 0.00226 → 0.00226.

Across the family:

| a | b = K′/K | `P(+1)/P(0)` measured | predicted | `P(−1)/P(0)` measured | predicted |
|---|---|---|---|---|---|
| 0.4 | 0.488978 | 0.04275 ± 0.00292 | 0.04026 | 0 | 6.5×10⁻⁵ |
| 0.5 | 0.569841 | 0.06129 ± 0.00391 | 0.06351 | 0 | 2.6×10⁻⁴ |
| 0.6 | 0.661751 | 0.09010 ± 0.00425 | 0.09314 | 0.00065 ± 0.00038 | 8.1×10⁻⁴ |
| 0.7 | 0.772738 | 0.12728 ± 0.00461 | 0.13097 | 0.00226 ± 0.00065 | 2.2×10⁻³ |

**Remark 4.18.** The two independent generators are `a ↔ a⁻¹`, and flipping the
black-vertex class on the **β family only**. (My first attempt flipped both
families, which is the same map as `a ↔ a⁻¹` — that is why it produced only two
of the four measures.) With the right pair, all four shifts appear:

| generators | `P(−1)/P(0)` | `P(+1)/P(0)` | implied `e` | Rmk 4.18 |
|---|---|---|---|---|
| — | 0.00247 | 0.13541 ± 0.0048 | 0.2541 ± 0.0043 | 1/4 |
| `a↔a⁻¹` | 0.13562 | 0.00247 | −0.2386 ± 0.034 | 3/4 |
| β-flip | 0.00490 | 0.95428 ± 0.0126 | 0.4942 ± 0.0016 | 1/2 |
| both | 0.01988 | 0.01711 ± 0.0017 | −0.0003 ± 0.0123 | 0 |

The `e = 1/2` case puts **exactly equal mass on two neighbouring atoms** for any
`b`, which nothing else in the family does. Its 4% deficit at `n = 96` is
finite-size: the deviation runs −58%, −30%, −12.5%, −4.0%, −2.4%, −2.5% at
`n = 32, 48, 64, 96, 144, 192`, decaying with a length of about 21 lattice units,
and is 1.4σ from an exact tie by `n = 192`.

**A fifth route to the period.** The `e = 0` alignment is shift-free, so
`P(±1)/P(0) = exp(−π/b)` measures `b` with nothing assumed — no cycle choice, no
elliptic identity, no spectral curve at all:

    b = 0.7873 ± 0.0137     (K′/K = 0.772738 → 1.1σ;  0.521828 → 19σ)

This is also an independent kill of the old `2b` reading: at scale `2b` the
`e = 0` alignment would give 0.131, and 0.0171 = `exp(−π/b)` is measured.

Code: `spatial_avg.py`, `align_avg.py`, `half_scaling.py`.


---

## 4. Limit shapes from Schottky data

Independently of the above, I built the pipeline of arXiv:2407.19462 /
arXiv:2402.08798 and validated it end to end.

**Amoeba and polygon maps** (`amoeba.py`) via the Poincaré series of
Proposition 41, with `z₀ = ∞` so the cross-ratio degenerates to a simple ratio.
Checks, on the Figure 21 data of [BBS]: `Im ζ_k` constant on the compact oval to
10 digits (Prop 31); `Im ζ_k` on the outer oval in multiples of `π`, jumping by
exactly `π` at each puncture, to 26 digits; `Re ζ` diverging at the train tracks.

**Ronkin function** (`ronkin.py`) via Krichever's `∇ρ = Δ`, integrating the exact
1-form. Path-independent to `3 × 10⁻⁷`; convex; affine on the amoeba hole. And,
unanticipated: `det Hess ρ = 0.1013212 ± 2×10⁻⁶` across twelve widely separated
points while the trace varies 35% — against `1/π² = 0.1013211836`. That is
Passare–Rullgård reproduced from the Schottky construction, and it was not built
in.

**Surface tension** (`tension.py`) as the Legendre dual, with `∇σ = x` to 6
digits and `det Hess σ = π²` to 6 digits.

**Limit shape** (`lp_solve.py`, `smooth_lp.py`, `arctic.py`): minimising
`∫σ(∇h)` as a linear program over tangent-plane epigraph variables — exact
energy, kinks handled as active constraints — with a log-sum-exp smoothing when
a unique minimiser is wanted. All three phases appear in the right arrangement,
with the arctic curve tangent to the boundary at the edge midpoints and the gas
facet interior.

**External check** (`fock_sample.py`, `fock_aztec.py`): sampling the
Fock-weighted model with a generalised shuffling algorithm (Janvresse–de la
Rue–Velenik) and measuring the facet slope. The coordinate map is derived, not
fitted — the four frozen corners give gradients exactly `(±½,0), (0,±½)`, which
fixes `s₁ = g_x + g_y + ½`, `s₂ = g_x − g_y + ½`. With the fit window taken from
the predicted facet extent (no reference to the sampled data):

| n | \|measured − predicted\| |
|---|---|
| 24 | 0.0163 |
| 48 | 0.0062 |
| 96 | **0.0008** |

At `n = 96` the measurement is `(0.4723 ± 0.0009, 0.5165 ± 0.0012)` against the
predicted `(0.4716546, 0.5170360)`. The prediction comes from the Schottky data
with no simulation anywhere in its derivation.

**Genus 2.** The same construction carries over and has also been checked
against sampling. Two distinct gas facets are predicted from the Schottky data
through the polygon map, and both are found in a sampled Fock-weighted
configuration at `n = 96` with 20 samples:

| | predicted | measured | distance |
|---|---|---|---|
| facet 1 | (0.2738, 0.3417) | (0.2811 ± 0.0076, 0.3378 ± 0.0061) | 0.0084 (0.9σ) |
| facet 2 | (0.6633, 0.7312) | (0.6499 ± 0.0084, 0.7195 ± 0.0085) | 0.0178 (1.5σ) |

(The Newton polygon is only defined up to translation; the predicted values are
shifted by `(+1, 0)` into the frame of the measurement.)

The configuration is checked three ways: the period matrix against Bobenko's
`jtem` code to `7 × 10⁻⁸`; the Kasteleyn sign condition (5) satisfied at every
face; and the facet slopes above.

**The sign condition is not optional and is easy to lose.** Equation (5)
requires `sign(W_f) = (−1)^{n+1}`, so `−1` for quadrilateral faces. An earlier
version of this measurement used Harnack data whose face weights came out all
*positive* — not a dimer model at all — and the gauge reconstruction takes
`|W_f|`, so the sampler ran happily and produced plausible numbers. It surfaced
only because changing `Im A` flipped the sign. Of sixteen configurations
surveyed, twelve satisfy the condition and four do not, with the same
train-track cyclic order in both groups, so the ordering condition of Theorem 1
does not by itself decide it.

Two things make the genus-2 case tractable. The Schottky–Klein prime form,
which the *edge* weight needs, requires holomorphic spinors — but in the *face*
weight (10) each train-track point occurs once in a numerator and once in a
denominator, so the spinors cancel and only `θ[Δ]` with an odd characteristic
survives, a lattice sum over `ℤ²`. And `θ` is 1-periodic in each component, so
the face weight depends on the discrete Abel map only through `η mod 1`, giving
a 2D lookup accurate to `6 × 10⁻⁵`.

Checks on the machinery: all six odd characteristics vanish at `0` to `10⁻²¹`;
the train-track factor of (10) is real to `4 × 10⁻¹⁵` (the M-curve prediction,
and not forced by the computation); the face weights are real to `10⁻¹⁵`.

The facets occupy a few percent of the limit shape, which is why the agreement
is at the `10⁻²` level rather than `10⁻⁴`.

Code: `genus2_fock.py`, `genus2_amoeba.py`.

---

## 5. Genus 3: the period matrix, off-diagonal entries included

Genus 1 tests one number. The substantive content of [BN] is the higher-genus
statement, where the discrete component is a **vector** and `τ = −B⁻¹` is a
matrix whose off-diagonal entries predict *correlations between gas facets* —
something with no genus-1 analogue.

### 5.1 A self-contained route to the curve

Rather than work from [BN]'s `α, β, γ` labelling, everything here comes from the
model's own Kasteleyn matrix. In diagonal coordinates
`(u,v) = ((x₁+x₂−1)/2, (x₂−x₁+1)/2)` the Aztec diamond graph **is** the square
lattice, so a periodic Aztec weighting is a periodic square-lattice dimer model
and `P(z,w) = det K(z,w)` is immediate. With `mv = 2` the curve is hyperelliptic,

    y² = D(z) = Bc(z)² − 4A(z)C(z),   w·P = A w² + Bc w + C

so the period matrix follows from real-axis quadrature. A `(2,4)`-periodic
weighting gives a Newton polygon with **three** interior points, `(−1,0), (0,0),
(1,0)` — genus 3, three gas facets.

The genus-1 fixture reproduces `b = 0.7727376617042` end to end (rel. err
`2×10⁻¹³`), which is the fourth independent route to §2's number and touches
neither elliptic identities nor cycle bookkeeping.

**Three errors that genus 1 structurally cannot detect**, each caught by a check
rather than by inspection:

* **Normalisation.** The normalised period matrix is `ℬ𝒜⁻¹`, not `𝒜⁻¹ℬ`. These
  agree at genus 1, so the fixture passes either way and hides the error
  completely.
* **Branch phases.** A consistent branch has `y = i^{2g+2−p}|D|^{1/2}` on the
  `p`-th real interval, so successive ovals and cuts enter with *alternating*
  signs — invisible with a single oval. Caught by the homology relation: the
  `g+1` real ovals must sum to zero, and do, to `2×10⁻¹⁸`.
* **The dual basis.** `B_k` is only defined up to adding `A`-cycles, which shifts
  `B` by an **integer** matrix. So the bilinear test is "`B − Bᵀ` is integral",
  not "vanishes".

With those fixed, `B` is symmetric to `10⁻¹⁸` with `Im B ≻ 0`, and — unforced —
satisfies `B₁₁ = B₃₃`, `B₁₂ = B₂₃`, the structure the weights' own reflection
symmetry demands.

### 5.2 Finding the facets, and choosing weights

The facets are read off the data, not assumed. The mean height's slope
`dh/d(4y)` takes exactly five plateau values, `−8, −4, 0, +4, +8`; divided by 4
these are `−2, −1, 0, +1, +2` — the Newton polygon's two vertices and its three
interior points. The `±8` plateaus have zero variance (frozen); the other three
are the gas facets, stacked along `y`.

Weights have to be chosen against a real tension: a wide amoeba hole gives a
large facet but a *rigid* phase, hence small `B_ii` and invisible atoms. Tuning
for hole size alone drove the holes to ~1.8 and `B_ii` to 0.39 — three facets,
none measurable. The configuration used has holes 0.64 and
`diag B = (0.634, 0.834, 0.640)`.

### 5.3 Result

`n = 192`, `K = 20000`, with `Im B` fixed from the curve and **only the three
shifts fitted**:

| atom | observed | predicted |
|---|---|---|
| (0,0,0) | 0.49785 | 0.49880 |
| (0,0,1) | 0.38460 | 0.38273 |
| (−1,0,0) | 0.03355 | 0.03222 |
| (−1,−1,0) | 0.02515 | 0.02441 |
| (0,−1,0) | 0.02420 | 0.02528 |
| (0,1,1) | 0.01455 | 0.01471 |
| (0,−1,1) | 0.00140 | 0.00133 |
| (−1,−1,1) | 0.00095 | 0.00092 |

Twelve atoms over three decades of probability, Pearson `χ² = 3.8` on 7 dof. The
correlations — which come from the off-diagonal entries alone:

| | measured | predicted |
|---|---|---|
| corr(Z₁,Z₂) | +0.3388 | +0.3357 (0.5σ) |
| corr(Z₁,Z₃) | +0.0992 | +0.1012 (0.3σ) |
| corr(Z₂,Z₃) | +0.2215 | +0.2192 (0.3σ) |

`χ² = 0.4` on 3 dof, stable across an erosion sweep of the facet mask spanning a
4× change in facet area (2097 → 476 faces), with the fitted shift identical to
three decimals throughout.

Two further checks:

* **The labelling is fixed by the off-diagonals alone.** The two facet↔component
  labellings with essentially identical likelihood (`−log L` 23368.8 vs 23369.0)
  are separated by the correlations by a factor of 76 in `χ²` (9.2 vs 703).
* **Marginal broadening.** The marginal of a multivariate discrete Gaussian is
  *not* a 1-D one of scale `B_ii` — summing out the other components broadens it,
  most for the facet coupled to both neighbours. Model marginal scales
  0.6137 / 0.9073 / 0.6338 against measured 0.6067 / 0.9200 / 0.6518, i.e.
  0.3σ / 1.5σ / 0.3σ. Facet 2's broadening from 0.834 to 0.907 is a second,
  independent measurement of the off-diagonals. (Reading those numbers as `B_ii`
  instead gives a spurious 10σ — the shift-independent product test of §3.6 is a
  genus-1 tool and does not survive to `g > 1`.)

### 5.4 Falsification

A good fit with three free shifts proves little on its own, so: a **second**
weight configuration `C`, with period matrix differing from `A` by up to 18% on
the diagonal, was computed and its matrix offered `A`'s data — given every
advantage, namely all six facet labellings and its own three free shifts.

| on A's data | `−log L` | atoms `χ²` | corr `χ²` |
|---|---|---|---|
| A's own matrix | 23715.8 | 3.8 / 7 | 0.5 / 3 |
| C's matrix | 23923.6 | 508.2 / 8 | 62.8 / 3 |

Rejected by `Δ(−log L) = 208` and a factor of 134 in atom `χ²`. The reverse holds
too: on C's own data, C beats A by `Δ(−log L) = 27.7`, with A forced to permute
its facets to `(1,0,2)` to approximate it at all. So the measurement determines
the period matrix; it is not being absorbed by the fitted parameters.

Code: `periodic_dimer.py`, `hyper_curve.py`, `hyper_g3.py`, `g3_sample.py`,
`g3_measure.py`, `g3_erode.py`, `g3_swap.py`, `g3_tune2.py`, `g3_asym2.py`.

---

## 6. The shift velocity, and why the orbit never closes

Everything above fixes the *scale* matrix `B`. The shift vector `e` is the other
half of Theorem 1.2, and it is where the quasi-periodicity in `N` lives.
Equation (19) makes `e` advance **linearly** on the Jacobian,

```
e^(kN) − e^(0) = N · k ( Σᵢ u(q₀,ᵢ) − ℓ Σᵢ u(p₀,ᵢ) ),
```

with some velocity `v`. If `v` is rational the orbit closes and the model is
genuinely periodic in `N`; if `v` is irrational it never closes, and that —
not any quasi-periodicity in the weights — is the phenomenon. BN's own §4.6
example happens to be the closed case, which is why it shows nothing.

### 6.1 `v` measured, and the `n`-parity term

The obvious model is pure linear advance, `e(n) = c + (n/2)v (mod 1)`, one
k-step per `n → n+2`. **It is misspecified**, and badly. Fitting it leaves
residuals with lag-1 autocorrelation `ρ = −0.997` across adjacent `n`
(permutation `p < 10⁻⁴`) — a near-perfect alternation, not noise. Odd and even
`n` are two different sublattices, and `e` carries a parity term:

```
e(n) = c + (n/2) v + (−1)ⁿ d   (mod 1)
```

This is the alignment of the weight pattern with the diamond — the same effect
as the orientation flip of the height function with `n` parity — and it is a
finite-`n` phenomenon, not part of `v`. Including it collapses configuration A's
residual scatter from **0.111 to 0.0070** (16×), with concentration `R = 0.999`
and amplitudes `d = (+0.111, −0.101, +0.124)`.

A global circular fit with the parity term, using every `n` at once, then gives

```
v_A = (0.285430 ± 0.000113, 0.415401 ± 0.000109, 0.285357 ± 0.000092)
```

errors by residual bootstrap with the design held fixed.

**Two estimator traps, both of which I fell into.** An earlier version of this
section quoted `v_A = (0.28548, 0.41538, 0.28539) ± 0.00014` from a bootstrap
ladder reading the endpoint pairs only. That error bar was not supported: it is
a circular concentration computed from the **two** pairs `(88,186)` and
`(89,187)`, which are adjacent and not independent. The ladder's answer is
nonetheless close to right, for a reason it never states — both pairs have
`Δn = 98`, which is *even*, so the parity term cancels identically. Separately,
a global fit whose errors come from resampling `n` **with replacement** reports
A's error as `±0.0020`, worse than the endpoint ladder using less data: that
bootstrap randomizes the design, and this estimator's precision comes from the
lever arm, so resamples that drop the extreme `n` collapse the baseline. The
design must be held fixed and only the noise resampled.

**Sampling still cannot settle rationality.** By Dirichlet some `p/q` always
fits; a measurement of precision `ε` bounds the period from below and no more.
Against the sharpened error, `2/7 = 0.2857142857` sits 2.5σ from `v₁` — excluded
only weakly. The decisive exclusion is §6.3's, from the curve.

### 6.2 `v` computed from the curve

Equation (19) cannot be applied verbatim here: BN's `(k, ℓ)` family needs a
Newton polygon with `2(k+ℓ)` boundary lattice points, and the diagonal-coordinate
diamonds used here have four. But the *shape* of (19) survives. On a
hyperelliptic curve the angles are the two points over `z = 0` and the two over
`z = ∞`, and the hyperelliptic involution relates them: with base point `∞₊`,

```
u(∞₊) = 0,   u(∞₋) = A,   u(0₊) = B,   u(0₋) = A − B,
```

so *any* integer combination of angle images is `mA + nB`. That is a
two-parameter ansatz against a measured 3-vector — overdetermined, hence a test
rather than a fit. It picks out

```
genus 1, (2,2):   v = −B
genus 3, (2,4):   v = −2B
```

Carried at 40 digits, with all `2g+2` branch points real and negative so `(0, ∞)`
lies on one sheet:

| | value | status |
|---|---|---|
| genus-1 fixture, `−B` | `0.2500000000000000000000168` | `= 1/4` to 22 digits |
| `A − B`, config A | `(−0.25, −0.50, −0.75)` to 22 digits | 4-torsion, free check |
| `A − B`, config C | `(−0.25, −0.50, −0.75)` to 22 digits | same, different curve |

The genus-1 fixture is the calibration: `v = 1/4` is known independently from
Remark 4.18, and the quadrature reproduces it to 22 digits. So the precision
claimed below is real.

### 6.3 The two agree, and `v` is irrational

| | computed from the curve | measured | |
|---|---|---|---|
| `v_A` | `(0.2855890797, 0.4154709760, 0.2853120189)` | `(0.285430, 0.415401, 0.285357)` | 1.4σ / 0.6σ / 0.5σ |

`χ² = 2.6` on 3 dof. Two independent routes — a Monte-Carlo fit to sampled
height functions, and a period computation on the spectral curve — agreeing on
all three components of configuration A.

**Configuration C agrees only in its labelling-invariant channels, and this is
unresolved.** Taken per component under the facet labelling of `g3_facets.py`,
C lands 3.8σ and 4.0σ away on components 1 and 3 (`χ² = 30`), while component 2
agrees at 0.2σ. The failure has a clear shape: C's measured `v₁ = 0.270372` and
`v₃ = 0.270010` are nearly equal, and the mean of the two predicted values is
`(0.265853 + 0.274804)/2 = 0.270329`. Both components sit on the average of the
pair — the signature of C's two *weak* facets being interchanged from one `n` to
the next. Three things support that reading:

* `e₁ + e₃` is invariant under the interchange, and against the curve's own
  `v₁ + v₃` with nothing fitted but offsets it gives residual sd 0.036 against
  0.104 for either component alone — 3× better. For configuration A the sum is
  slightly *worse* than the components (0.0099 vs 0.0072 / 0.0057), which is
  what summing uncorrelated noise does when there is no interchange to cancel.
* A one-dimensional scan over `D = v₃ − v₁` with the interchange assigned per
  `n` recovers `|D| = 0.00940` against the curve's `0.00895` — 5% in magnitude.
* The same scan on configuration A returns an interchange rate of **0.00** out
  of 31 points and reproduces the per-component fit to six digits, so the
  per-`n` freedom is not manufacturing the agreement.

But the scan's `D` comes out with the **opposite sign**, i.e. it wants
components 1 and 3 globally transposed, and that transposition cannot be
justified: C's `Im B` has `B₁₁ = 0.694` against `B₃₃ = 0.529`, 24% apart, so the
two components are strongly distinguishable and the labelling is not free. The
natural independent check — which labelled facet has the broader atom
distribution — is **confounded**: C's facet 3 has 175 faces, so it is also the
noisiest, and measured sds `(0.909, 1.075, 1.850)` running opposite to `B`'s
diagonal is equally well explained by "broadest = noisiest" as by a
transposition.

So what C establishes is the invariant combinations — `v₁ + v₃` is itself
unchanged by the transposition:

| configuration C | measured | curve | |
|---|---|---|---|
| `v₁ + v₃` | `0.540474 ± 0.000563` | `0.540657` | 0.3σ |
| `v₂` | `0.397195 ± 0.000262` | `0.397145` | 0.2σ |

(The same channels for A: `v₁ + v₃ = 0.570788 ± 0.000156` against `0.570901`,
and `v₂` as tabled — 0.7σ each.) C therefore confirms `v = −2u(0₊)` in every
channel its facet data can actually speak to, and its individual weak-facet
assignment is an open item, listed in §7.

Rationality is then decidable, because a *computed* number can be tested far
harder than a measured one. **The discriminator is the partial-quotient
pattern.** If `v = p/q` with modest `q`, its continued fraction terminates and
the tail is pure quadrature noise, which shows up as one astronomically large
partial quotient. The genus-1 fixture does exactly that:

```
B  = [0, 1, 2, 1, 3718120517003592139456, 6, ...]      ->  exactly 3/4
```

All six genus-3 components instead have ordinary partial quotients — maxima
between 13 and 311 — no termination, and the best rational with `q < 10⁶` misses
by `5×10⁻¹³` to `3×10⁻¹²` rather than by zero. In particular `2/7 = 0.2857142857`,
which sat 0.1σ from the coarse measurement, is excluded outright: it differs from
`v₁` in the fourth decimal.

```
v_A − v_C = (0.019735920423, 0.018325970377, 0.010507863355)
```

exactly, from the two curves with no sampling anywhere. Measured, the
labelling-invariant difference `(v₁+v₃)_A − (v₁+v₃)_C = 0.030314 ± 0.000585`
against the curve's `0.030244` — 0.1σ, and 52σ from zero. So `v` demonstrably
moves with the weights, which is the part of the argument that does not depend
on any single `v` being irrational: `v` is an Abel-map expression in the angles,
the angles move continuously with the edge weights, and a continuously varying
quantity is irrational for almost every parameter value.

So: `v` is irrational, the orbit does not close, and the dependence on `N` is
quasi-periodic. The genus-1 case is torsion (`v = 1/4` exactly), which explains
why the one worked example in the paper is periodic and the phenomenon is
invisible there.

**One caveat on the code.** `abel_exact.py`'s automatic `RATIONAL` flag is
mis-calibrated — it reports "no exact rational" for the genus-1 `B`, which *is*
exactly `3/4`, because the terminating convergent's error sits just above its
threshold. The conclusion above rests on the partial-quotient pattern, which is
unambiguous; the flag should be ignored or rewritten.

Code: `abel_v.py`, `abel_exact.py`, `shift_vs_n.py`, `shift_g3.py`,
`shift_g3c.py`, `shift_ladder.py`, `g3_facets.py`.

---

## 7. What I am least sure of

Attacked in order of what turned out to be tractable. Three of the seven moved;
two were reframed; one is unchanged; one is untouched.

### 7.1 The contour-integral route: the gas inverse now works; the `a = 0.7`
application does not yet use it

Two earlier claims in this subsection were withdrawn (exponents as `e₁`/`e₂`
step counts; then as `u // 2`, which repaired one diagonal ray and left 27 of 36
offsets wrong). The third attempt, `gasinv2.py`, does the split the contour
integral actually requires, and this time it is validated across the domain.

**The period lattice**, which neither predecessor had. `E₁ = (1,1)` and
`E₂ = (−1,1)` are not translations of the vertex set — `E₂` maps black to white
— and `bclass` depends on `(x₁+x₂) mod 4`, which `E₁` shifts by 2. The
translations preserving classes and weights are generated by `2E₁ = (2,2)` and
`2E₂ = (−2,2)`: a cell of area 8 holding 4 vertices, 2 black and 2 white, which
is *why* `K(z,w)` is 2×2. So `z, w` are conjugate to `2E₁, 2E₂`, a displacement
`(c₁,c₂)` has `p = (c₁+c₂)/4`, `q = (c₂−c₁)/4`, and those are integral only once
the within-domain offset between class representatives is removed. `gasinv2`
removes it explicitly; nothing is rounded.

**Validation**, in order of increasing force:

* every white/black pair is period-lattice related once the representatives are
  removed (0 inconsistent pairs);
* all 36 offsets in `[−5,5]²` converge monotonically in *absolute* error,
  median `6.6e−3 → 3.1e−3 → 1.5e−3` at `n = 32, 48, 64`. The one offset whose
  *relative* error rises, `(3,−5)`, does so because the exact entry crosses zero
  (`0.0292 → −0.0049`, heading for the gas value `−0.008385`) while `|ex−gf|`
  halves;
* all four class pairs calibrate to domain shift `(0,0)`, so the representatives
  are right rather than lucky;
* assembled entrywise at `L = 8`, `n = 64`: `max|M_exact − M_gas| = 4.8e−3`
  against `max|M| = 0.386`;
* **the defining test** — the gas inverse is the `n → ∞` limit, so the exact
  finite-`n` computation must converge onto it, and does:

| `L` | `n=32` | `n=48` | `n=64` | `n=96` |
|---|---|---|---|---|
| 4 | `6.2e−3` | `3.0e−3` | `1.5e−3` | `3.4e−5` |
| 6 | `1.1e−2` | `4.5e−3` | `2.1e−3` | `2.4e−4` |
| 8 | `2.1e−2` | `9.7e−3` | `4.7e−3` | `2.9e−4` |

(`|P(0)_exact − P(0)_gas|`; the variance behaves the same way.) A wrong formula
has no reason to be approached from below by an independent computation at four
values of `n` and three separations.

**What is NOT done.** `gas_fluct.py` uses an ad-hoc horizontal dual path, and
that observable has `Var[h(x)−h(y)] ∝ L`. I took that for a bug — a gas phase
has bounded height fluctuations — but the *exact* inverse gives the same linear
growth (Var 1.92457 exact against 1.93450 gas at `L = 8`, `n = 64`), so it is a
property of the path, not of the inverse: both up-edges of a black vertex carry
the same sign there, so it is not the standard height increment. Two blind
alleys on the way, recorded because each cost a cycle: the unit torus *is*
inside the gas hole (0.502 clear of the amoeba at `r₁ = 0`), and `gasinv`'s
docstring `P` *is* exactly the true characteristic polynomial (ratio 1 to
`2e−16`) — my first comparison said otherwise only because I guessed the weight
pattern as `[[a,1],[1,a]]` instead of taking the derived
`periodic_dimer.johansson_22`, which is the error §5 already warns about.

So the remaining work is well-scoped and is not about the inverse. It is NOT,
as an earlier version of this paragraph said, to port `conditioned.py`'s path:
that observable is the wrong one (below). It is to apply `gasinv2` to §3.6's
spatial average, which is the correct observable, giving the gas-facet
distribution with no finite-size error and a second, sampling-free route to
§3.3's diagnosis. Not done here.

**The gas inverse applied: §3.3's contamination computed from the curve.**
The discrete component of Theorem 1.2 is intrinsically a finite-`n` object — it
is the integer global height shift the frozen boundary forces — so no
full-plane computation can produce one. What the gas inverse gives is the
*local* fluctuation, which is precisely §3.3's contamination, and whose size
rested on sampling alone, sharing its entire dependency set with the retracted
claim itself.

The first attempt failed on a hand-rolled dual path (both up-edges of a black
vertex given the same sign), whose variance grew linearly in the separation.
Reusing `ndep.faces_and_steps`, whose signs alternate with parity and which
underpins §3 and §5, fixes it, and the variance saturates as the gas phase
requires:

| `D` | 1 | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|
| `Var`, gas (`n = ∞`) | 0.1007 | 0.1756 | 0.2019 | 0.2074 | 0.2088 | 0.2092 | 0.2093 |
| `Var`, exact `n = 64` | 0.1013 | 0.1768 | 0.2071 | 0.2204 | 0.2369 | 0.2637 | 0.3039 |

The exact values track the gas limit to `D ≈ 4–6` and then diverge, which is
the facet half-width at `n = 64` (`≈ n/24 ≈ 2.7`): the finite-`n` path leaves
the facet, while at `n = ∞` the facet is infinite and the variance saturates.
That is the finite-size ceiling being removed, on the correct observable.

| `a` | `Var(∞)` | per-side mass | §3.3 claims (sampling) |
|---|---|---|---|
| 0.3 | 0.04315 | 0.02157 | — |
| 0.5 | 0.11282 | **0.05635** | ~0.05 |
| 0.7 | 0.20932 | **0.10373** | ~0.11 |

Agreement at both values of `a`, so a two-point match rather than a
coincidence, and at `D = 1` exact and gas agree to five digits at `a = 0.3` and
`0.5`. **So §3.3's diagnosis now has a second route, sharing nothing with the
first** — no sampling, no facet observable, no shuffling.

**But §3.3's stated MECHANISM does not reproduce its own numbers.** Convolving
the true discrete component with the computed fluctuation:

| | `P(+1)/P(0)` | `P(−1)/P(0)` |
|---|---|---|
| convolution, `m = 0.1037` | 0.2574 | 0.1308 |
| convolution, `m = 0.0523` | 0.1880 | 0.0602 |
| §3.3 measured, single face | **0.1229** | **0.1323** |

The measured distribution is far more symmetric than either convolution. So the
*size* of the contamination is confirmed, and the account of how it manufactures
the near-symmetry is not. The likeliest reason is the convolution's own
assumption: the local fluctuation and the global shift are not independent, since
conditioning on the shift changes the local statistics, so a convolution is at
best an approximation. §3.3's conclusion is unaffected — it rests on §3.6 and on
the other routes, not on this mechanism — but the mechanism as written is
unverified, and the near-symmetry remains unexplained.

**§3.2's observable, fourth and I believe final statement — this time with a
mechanism and an identity rather than an inference.** I have twice demoted this
table and once restored it, each time by reading off one number. Here is what it
actually measures.

*Why its distribution is exactly symmetric.* For the translation-invariant
full-plane measure, `M_kl = K^{-1}[w_k, b_l]` is Toeplitz, and reversing the
path transposes it. Since `det(I + D Mᵗ) = det(I + M D) = det(I + D M)` by
Sylvester, `φ(−θ) = φ(θ)`, so the characteristic function is real and the pmf
is **exactly** symmetric — for any straight path, unavoidably. That is why the
atoms agree to seven digits rather than two or three, and it rules out
"approximately symmetric by contamination" as the explanation. (A midpoint-parity
mechanism was my first guess and is wrong: every start offset tested gives ratio
1.000.)

*What it therefore measures.* Both endpoint faces lie in the same gas facet, so
the discrete component — a single global integer shift — cancels **identically**
in their difference. §3.2 measures pure local gas fluctuation, with no discrete
component present at all. §3.3 is right that it is not the discrete component,
and its stated mechanism (discrete component convolved with contamination) is
wrong, which is exactly why that convolution failed to reproduce its own
numbers.

*The identity, in its final and much stronger form.* Two earlier revisions of
this paragraph got the scope wrong — first claiming `DG(2b)` for the local
fluctuation outright, then narrowing it to diagonal-class pairs with a universal
tail. Both were reading one quantity when there are three, and the right
statement is about the LOCAL HEIGHT, not about differences.

Every measurement here runs from a face at offset `off` to `off + (D, 0)` with
`D` even, so **both endpoints lie in the same class** and each measured law is a
SELF-DIFFERENCE of that class's local-height law `μ_c`. Undoing the
self-difference identifies `μ_c`:

| face class | measured `P(1)/P(0)` | `μ_c` |
|---|---|---|
| (1,0) | 0.034287415 | **`DG(b)`, shift 0** |
| (0,1) | 0.500294179 | **`DG(b)`, shift 1/2** |
| (0,0), (1,1) diagonal | 0.130972494 | difference is `DG(2b)`; see below |

with `b = K′/K`, `k² = 1 − a⁴`. Checked at three values of `a`, against the
self-difference of the stated `μ_c` computed independently:

| `a` | diagonal | (1,0) | (0,1) |
|---|---|---|---|
| 0.7 | `1.3e−6` | `9` digits | `7` digits |
| 0.5 | `2.5e−10` | `7.4e−11` | `4.8e−10` |
| 0.3 | `3.1e−15` | `4.9e−15` | `1.3e−15` |

**The content.** The scale `b` and the half-integer shift structure of Theorem
1.2 are already present in the purely LOCAL gas statistics — on the full plane,
with no diamond, no frozen boundary and no global constraint. `b` is Theorem
1.2's own scale, and the shifts 0 and 1/2 are two of Remark 4.18's four
alignments `{0, 1/4, 1/2, 3/4}`.

**And the diagonal class is genuinely different.** Its difference law is `DG(2b)`
(verified to `8.2e−14` at `a = 0.5`), but `DG(2b)` admits **no convolution square
root among probability measures**: its Fourier transform is positive
(`min = 0.585`) so the square root is real, yet inverting it gives negative
mass, `−1.82e−3` at `k = ±2`. So the two diagonal-class heights are not
independent at any separation, even though the law saturates. That is the one
part of this I cannot account for: in a gas phase correlations decay
exponentially, so asymptotic independence is what one expects, and the
diagonal class does not have it.

**This closes the factor of 2 for good.** §3.2 measures a diagonal-class
difference, whose law is `DG(2b)` — doubled scale, zero shift — while Theorem
1.2's discrete component is `DG(b)` with shift `1/4`. Two laws, both built from
`b`, differing by exactly the factor of 2 in scale. §3.2's table is a correct
determination of `b`, and the route count of five stands.

*Status: half proved, half refuted, and the target restated exactly.*

The characteristic function across a length-`r` path is the Toeplitz determinant
`det(I + D(θ) M_r)` with `M` the gas inverse. Along a straight path `M` is
**exactly block-Toeplitz with period 2** (block differences vanish to
`0.000e+00`), `d₀ = i a` on every crossed edge, and the signs alternate — so the
symbol `Φ(k; θ)` is `2 × 2`, built from the blocks of `I + D M`.

**Proved (modulo the strong Szegő theorem): the saturation.** The geometric mean
of `det Φ` is 1 —

| | `θ/2π` = 0.03 | 0.08 | 0.13 | 0.18 | 0.23 |
|---|---|---|---|---|---|
| `\|G − 1\|`, `a = 0.7` | `1.1e−13` | `7.9e−13` | `1.2e−12` | `6.3e−13` | `4.9e−14` |
| `\|G − 1\|`, `a = 0.5` | `4.1e−20` | `2.6e−19` | `1.1e−16` | `1.1e−18` | `1.1e−16` |

so `G(θ) ≡ 1` and the determinant neither grows nor decays in `r`. That is
exactly the bounded-variance (smooth-phase) property, obtained from the symbol
rather than observed. `tr Φ − 2` runs 0.035–0.57 at these `θ`, confirming they
are non-degenerate.

**Refuted: the scalar route.** `E_scalar = exp(Σ_k k c_k c_{−k})` on
`log det Φ` comes out `1.000000000` at every genuine `θ`, while the true limit
is not 1. For a genuinely block symbol `det T_L(Φ) ≠ T_L(det Φ)`, so the scalar
constant carries none of the content. The remaining step needs the matrix
(Szegő–Widom) constant, i.e. a Wiener–Hopf factorisation of `Φ`.

**A caution recorded.** Evaluating at `θ/2π ∈ {0, 0.25, 0.5}` makes `Φ ≡ I`
identically (`det − 1` and `tr − 2` both `~1e−32`), because `Δh ∈ 4ℤ` makes `φ`
periodic with period `π/2` and `D` vanishes there. A first pass read that as
"the symbol is unipotent"; it is an artifact of the degenerate points, and only
`θ/2π ∈ (0, 0.25)` is informative.

**The symbol's structure, measured.**

* `det Φ(k) ≡ 1` — the symbol is `SL(2,ℂ)`-valued. The residual is path
  truncation and shrinks with the decay rate: `1.9e−6` at `a = 0.7`, `2.4e−11`
  at `a = 0.5`. This is the clean form of the `G ≡ 1` statement above
  (pointwise, not merely in geometric mean), and it is what gives saturation.
* Both eigenvalues have modulus exactly 1, so `Φ` is in the elliptic conjugacy
  class with eigenvalues `e^{±iα(k)}`, and `tr Φ ∈ (−2, 2)` throughout
  (`[1.483, 1.673]` at `a = 0.7`, `θ/2π = 0.10`).
* The discriminant `T² − 4` stays `≥ 1.2` in modulus on `|z| = 1`: no branch
  points on the contour, so a Wiener–Hopf factorisation with zero partial
  indices should exist.
* The eigenvectors are strongly `k`-dependent (`|1 − |⟨v(0), v(k)⟩||` reaching
  0.90), so the problem does **not** split into two scalar ones.
* **`tr Φ(k)` is analytic with all harmonics, not a Laurent polynomial** —
  `c₁ = 5.0e−3` but `c₂ = 7.4e−3`, `c₃ = 4.2e−3`, and `1.8e−3` beyond. So the
  spectral curve `λ² − T(z)λ + 1 = 0` is not an algebraic genus-1 curve, and the
  hoped-for mechanism — that the symbol's own curve is the model's elliptic
  curve, making the theta function manifestly its theta function — is **dead**.

**The target, stated exactly, with the convention pinned.** The direct
determinant equals the theta ratio at argument `4θ` (the height quantum), exact
at every `θ` tested: at `a = 0.5`, `θ/2π = 0.05, 0.08, 0.10, 0.15, 0.20` gives
`0.922072836, 0.839265025, 0.796100823, 0.796100823, 0.922072836` against
`θ₃(4θ|q)/θ₃(0|q)` to all nine digits, `q = e^{−π/2b}`. So what must be shown is

```
Szego-Widom constant of  Φ(k; θ)   =   θ₃(4θ | q) / θ₃(0 | q),   q = e^{−π/2b}
```

**And an attempt at it failed.** Evaluating Widom's constant as
`det(T_N(Φ) T_N(Φ^{-1}))` gives `0.704365782` at `a = 0.5`, `θ/2π = 0.08`,
against the true `0.839265025`. The value is `N`-independent (identical at
`N = 10, 20, 40`), so it is a stable quantity and not a convergence failure —
either the operator ordering, the block-index orientation, or the form of the
constant is wrong. I did not chase it: fixing a formula by trying conventions
until one matches is how the errors logged in §7.5 were produced. Evaluating
this constant properly is Riemann–Hilbert work and is the honest hand-off
point.

*Why §3.6 can see the shift and §3.2 cannot.* Any height difference between two
faces is symmetry-forced as above, so no such observable can ever reveal the
shift `e = 1/4`. The shift is only visible relative to a fixed reference, which
is what §3.6's spatial average has — its BFS tree is rooted at the frozen
boundary.

### 7.2 MOSTLY RESOLVED: the shift vector is no longer fitted

§6 identifies `v = −2u(0₊)`, which predicts `e`'s entire `n`-dependence. For
configuration A, 93 fitted shift components collapse to **6** free numbers, and
the velocity contributes none of them:

| model | free parameters | mean residual sd |
|---|---|---|
| `e` free at each `n` | 93 | — |
| `c + (n/2)v`, `v` fitted | 6 | 0.1122 |
| `+ (−1)ⁿd`, `v` fitted | 9 | 0.0065 |
| `+ (−1)ⁿd`, **`v` from the curve** | **6** | **0.0066** |

Fitting `v` buys nothing over taking it from the curve. What remains fitted is
the constant offset `c` and the parity amplitude `d` per component, and `d` is
**not** any of the obvious closed forms — against `d = (+0.1112, −0.1008,
+0.1242) ± 0.0017`, every candidate is rejected at ≥ 7.6σ on some component:

| candidate | `v/4` | `v/2` | `1/8` | `(1−v)/4` | `1/4` |
|---|---|---|---|---|---|
| worst component | 36.6σ | 61.1σ | 13.8σ | 37.8σ | 87.2σ |

(`1/8` fits component 3 at 0.6σ and misses component 1 by 7.6σ, so it is a
coincidence, not a pattern.) The three `d` differ in sign and magnitude, so
they are not a universal constant either. Predicting `c` and `d` from the
divisor is the remaining gap, now 6 numbers rather than a free function.

**Update: odd `n` is predicted from the spectral data; even `n` is not.**
Rather than `c` and `d`, the cleaner targets are the two per-parity offsets
`o_p = ⟨e(n) − (n/2)v⟩` over `n ≡ p (mod 2)`, with `v` from the curve.
`divisor_t.py` computes the Kenyon–Okounkov divisor `D_v` (common zeros of a
column of `adj K(z,w)`, one point per compact oval) for every vertex of the
fundamental domain.

*Internal check, passed.* KO says `u(D_v) − u(D_{v'})` is an angle combination.
Here every angle lies over `z = 0` or `∞`, so the differences must be torsion,
and they are: `(1/2, 0, 1/2)`, `(1/4, 1/2, 3/4)`, `(3/4, 1/2, 1/4)` to `1e−8` on
both configurations. This passes for exactly one sign convention out of
sixteen, which fixes it. Black-vertex divisors are the hyperelliptic
involutions of the white ones.

*Odd `n`.* With `S0 = Σ_k s_k J_k` over white vertex 0's divisor (`J_k` the
normalised oval integral from the lower branch point, `s_k` the sheet):

| | `S0 − A/2 (mod 1)` | measured `o_odd` | |
|---|---|---|---|
| A | `(0.1178, 0.2055, 0.7896)` | `(0.1169, 0.2056, 0.7923)` | −0.5σ / 0.1σ / 2.4σ |
| C | `(0.1926, 0.1810, 0.7683)` | `(0.1901, 0.1788, 0.7704)` | −1.0σ / −0.6σ / 0.6σ |

The continuous part is computed outright. The discrete part (`−A/2`, i.e.
Riemann constant, Weierstrass base and angle terms, all in `½A + ¼Z³` here) was
**found by a lattice scan on A** (best of ~4×10⁵ candidates, so A on its own
proves nothing) and **then applied to C with nothing refitted**. A different
curve and a different divisor give ≤1σ on all three components; A and C's
predictions differ by up to 30σ of C's error, so this is not a constant that
fits everything. Read: `e_ours = −e_BN`, which is the known height sign flip,
with `t = Δ − u(D) − d(v)` as in BN (20). Not yet derived: the `−A/2` from BN's
own angle labelling.

*Even `n`: unexplained, and not by any convention tried.* `o_even` matches no
image of the divisor under sign, component permutation, black-vs-white vertex,
or added lattice/torsion, jointly across A and C (best 21σ). `o_even − o_odd`
is weight-dependent and non-lattice, so by KO it is **not** an alignment change.
This is awkward: BN's theorem is stated for sizes `kℓN`, which are even. So
the case the theorem covers is the one that doesn't match. The likeliest
explanations are that our `n` is offset from BN's size by one, or that the
even-`n` measurement frame has a defect the odd one doesn't.  Code: `divisor_t.py`, `shift_constant.py`.

*Follow-up: the size is not off by one (BN Fig. 4: a size-4 diamond has 20
black vertices, i.e. order 4), and the even-`n` measurement is not broken. What
the parity really is: a colour swap.* At fixed `n = 96`, translating the weight
pattern (`shift_translate.py`, K = 4000 each) gives

| translation | colour | `Δe` measured | KO prediction |
|---|---|---|---|
| (0,2) | kept | (0.495, −0.012, 0.482) | (1/2, 0, 1/2) |
| (1,1) | kept | (0.748, 0.474, 0.217) | (3/4, 1/2, 1/4) |
| (1,0) | swapped | (0.769, 0.190, 0.737) | — |
| (1,0) − (0,1) | kept | (0.241, 0.489, 0.740) | (1/4, 1/2, 3/4) |

So colour-preserving translations move `e` by exactly the torsion vectors
`divisor_t.py` predicts, which validates the even-`n` pipeline at a BN size.
A colour-swapping translation moves it by a non-lattice amount. That amount
equals `o_even − o_odd`, so `n → n+1` acts on `e` as a colour swap, which is
what `σ = −1` on odd `n` already said. The facet-average `e` is also unchanged
when only the facet core or either half of the faces is used. Of the two
colour classes, the one containing odd `n` is `S0 − A/2`. The other matches no
image of the white or black divisor, of either reflected weight pattern, or of
`±2S0`, under any sign, permutation or added lattice element (joint A+C, best
> 6σ). Open: which class BN's `w₀,₀` convention selects, and what the second
class is.

### 7.3 RESOLVED, by discovering the premise was false

The item was: no configuration has three healthy facets *and* `B₁₂ ≠ B₂₃` by
more than 4.6%, so the two correlations are not independently distinguishable.
Three separate things were wrong with it.

**The asymmetry was never the obstacle.** Samples needed to separate the true
period matrix from the one with `b₁₂` and `b₂₃` interchanged, at fixed shift:

| configuration | `\|b₁₂ − b₂₃\|` | samples for 5σ |
|---|---|---|
| A | 0.00046 | 25–76 **million** |
| B | 0.01916 | **11,000 – 28,400** |
| C | 0.01284 | 21,000 – 94,200 |

The runs already use `K = 20,000`. So 4.6% is comfortably detectable and A's
0.11% never will be; the original inference was drawn without a power
calculation.

**The search's objective was backwards.** `g3_asym.py` *maximised* the
asymmetry subject to a floor on facet size, and maximising it is exactly what
starves a facet — configuration B's facet 1 is 24 faces at `n = 96` and empty
under erode 10. Given the power table, 2% suffices, so facet health should be
the objective and the asymmetry the constraint.

**And the reason it was never run that way was a cost premise that is false.**
`g3_asym2.py` checks facet sizes "afterwards by a short sampling run, which is
the ground truth anyway", which I read as minutes-to-hours per trial, and went
looking for a cheap curve-side proxy. Two attempts, both failed, both with
clear causes worth recording:

* **amoeba holes** (`hole_tune2.py`). A bounded complement component says the
  gas *phase* exists in the infinite model, not that its facet lands inside a
  finite diamond at a usable size. False positive on the first new
  configuration it was applied to — config D resolved three components with
  smallest extent 1.54, and its facet 1 has **0** faces by sampling.
* **exact finite-`n` facet sizes from `K^{-1}`** (`facet_exact.py`). Correct in
  principle, and the selected sparse inversion agrees with
  `g3_sample.exact_edge_probs` to `5e−15`. But `Σ_e p_e = |B|` is an exact
  identity and therefore a free self-check, and it fails: relative error
  `1e−15, 2e−13, 2e−9, 9e−4` at `n = 16, 32, 40, 48`, with probabilities
  exceeding 1 beyond that — `cond(K) ~ 10^{0.252n}`, the same ceiling §3.5
  documents. Exact equilibration buys ~70× at `n = 40` and does not extend the
  range. And at `n ≤ 40` the facets have not developed: **every** configuration
  including A has an empty facet there. The accurate regime and the informative
  regime do not overlap, so this cannot work in double precision.

Then I measured the thing I had assumed. **Facet health by sampling at
`n = 96` costs 9–17 seconds** — the descent dominates, the height profile
itself is 2–3 s — against ~19 s for the period matrix. The ground truth was
never expensive, no proxy is needed, and neither of the above was necessary.

`g3_search2.py` is the search: stage 1 the period matrix (reject unless
`asym ≥ 2%`, `min diag ≥ 0.5`), stage 2 the real facet sizes from
`g3_erode.facet_masks` on a sampled profile — the same detector and observable
as §5, so anything that passes can actually be measured. Most proposals fail
stage 1, so the average trial is ~20 s. Early output reaches
`asym = 0.051` with facets `[491, 121, 109]` against a threshold of 120, so
feasible configurations appear to be within reach rather than absent.

If a long run finds nothing, that is now evidence about the `(2,4)` diamond
family itself rather than about the search, and the item should be restated as
a property of the family.

### 7.4 UNBLOCKED: configuration C's facet 1 ↔ 3 assignment

Still unresolved for C itself, but no longer blocked. §7.3's ground-truth search
found a usable configuration in seven trials — **configuration E**:

```
Im B  diag (0.6689, 1.0447, 0.5579),  b12 = 0.22392, b23 = 0.21356
facets at n = 96:  [471, 171, 180]      asym 0.0237
```

Three healthy facets, and — the point for this item — predicted marginal widths
`(0.4667, 0.3362, 0.1047)` at the operative shift, so facets 1 and 3 differ by
a factor **4.46** in width. C's own width test was confounded because its facet
3 is both narrowest in `B` and noisiest to measure; E's is not, so a measurement
on E fixes the position-ordering-versus-component-ordering question outright,
which is what C's assignment turns on.

What E does *not* settle is §7.3's other half: its `|b12 − b23| = 0.0104` puts
the `b12 ↔ b23` swap test at **68,100** samples, against 20,000 for the usual
runs. So the search objective has been flipped — healthy facets are now known
to be attainable, so the binding constraint is the asymmetry, and it maximises
asym subject to the facet floor rather than the reverse. The log shows
asym 0.057–0.059 reached with facets `[597, 119, 65]` and `[528, 158, 57]`, i.e.
facet 3 just under the threshold, so a configuration with both looks close.

### 7.5 ATTACKED: the methodological item, which is still the important one

The retracted §3.3 claim survived every internal consistency check because its
two "independent" routes shared the observable that was wrong. The missing check
is not another consistency test but a **dependency audit**: for each claim, list
what its confirmations have in common, and treat a claim whose routes share a
single point of failure as untested in that direction however many routes agree.

`audit_shared.py` records that graph explicitly and reports the intersection per
claim. It is hand-maintained on purpose: what matters is the *mathematical*
dependency — which observable, which convention, which identity — and that is
not visible in the call graph. The single-face observable and the spatial
average share nearly all their code and differ in the one place that mattered.

Run on the claims above it flags the retracted one correctly, naming the shared
observable, using only the dependency table and no knowledge that the observable
was wrong. It also flags two things I had not noticed:

* **`v` irrational is a single-route claim.** 22 digits of precision is not
  independence — a wrong A-period normalisation would give a wrong `v` to 22
  digits just as cheerfully. The genus-1 fixture (`v = 1/4` exactly, known from
  Remark 4.18) is the only external anchor, and it constrains the Abel
  normalisation but not the curve.
* **§5's four genus-3 checks have identical dependency sets.** Atoms,
  correlations, marginal broadening and the A-vs-C falsification test different
  *features* of one model against one measurement, which is worth something, but
  none of them is an independent route.

By contrast `v = −2u(0₊)` has two routes sharing *nothing* — a Monte-Carlo fit
to sampled heights, and an Abel integral on the curve — which is the strongest
structure in these notes.

**It has already caught me twice, in this same pass.** §7.3 above describes a
facet-health proxy I calibrated on the three configurations whose facet sizes I
already knew, found consistent across all three, and then trusted on a fourth —
where it failed outright. Three points, a plausible monotone trend, no held-out
test, and the calibration set was the same set that motivated the proxy. That is
the §3.3 failure mode exactly: a quantity that agrees everywhere it has been
checked, checked only where the answer was already known. The audit's rule —
agreement is evidence only to the extent the routes can fail independently —
applies to a proxy and its calibration set just as it does to two computational
routes.

And again in §7.1: I checked the gas inverse on three offsets along one
diagonal ray, watched the error shrink with `n` at all three, and reported the
route resolved. A sweep over all offsets in `[−5,5]²` shows 27 of 36 wrong, with
errors that do not shrink with `n` at all. Identical shape to the proxy failure
and to §3.3 itself: agreement everywhere it was checked, checked only where
agreement was easy. The lesson is not "check more cases" but "the validation set
must be chosen by someone who is not the person who wrote the formula" — or,
failing that, swept exhaustively over the domain the formula claims, which is
what `gasinv_validate.py` now does.

A third instance, which I then got wrong twice over: I demoted §3.2 from an
independent route on the strength of §3.3's prose, without running the code —
and recorded that demotion here as an error. It was not an error. Running the
code later confirmed the demotion and refuted the "correction". So this entry
was itself a false confession, written in the same reflex as the rest: a
plausible account accepted without printing the object.

A fourth instance, and the worst, because I reversed a correct statement.
I had §3.2's observable right; then "corrected" it on the strength of its
one-sided ratio matching theory to seven digits, without printing the other
side; the distribution is symmetric to seven digits where theory demands a
2000:1 asymmetry. Three of these four failures are literally the same act:
confirm a formula on the slice that is convenient (one diagonal ray, one fixed
black vertex, one side of a distribution, three known configurations) and
generalise. The habit that fixes it is not "check more" but "print the whole
object" — the asymmetry was one line of output away throughout.

A fifth instance, an hour after the fourth: I verified the scale-`2b` identity
at one starting offset, pushed that offset to saturation, matched three atoms to
`1e-14`, and committed it as a statement about the local fluctuation. Other
offsets saturate to different `k = 1` atoms. The committed claim had to be
narrowed to diagonal-class face pairs. The precision of the check (fourteen
digits) was no protection at all, because precision and generality are
independent and I kept spending effort on the first while assuming the second.

What the audit does not do is say which shared dependency is wrong, or that any
is. It converts "two routes agree" into "two routes agree, and here is the one
thing that would fool both", which is the question that had not been asked.

### 7.6 UNTOUCHED: the genus-2 limit shape away from the facets

Only the two gas-facet *locations* are validated against sampling (§4, 0.9σ and
1.5σ). The arctic curve, frozen boundary and liquid-region height are predicted
from the Schottky data and never checked. This needs a genus-2 Fock-weighted
sampling run and a profile comparison; it is the one item here I have not
started. (An earlier version of this bullet denied the facet check too,
contradicting §4; that was my error, not a second result.)

### Genus-3 local gas laws, exact (Nov 27)

`gas_g3.py`: full-plane gas Gibbs measure of the (2,4) model, one per bounded
amoeba hole. The inverse is the torus Fourier coefficient of `K(z,w)⁻¹`, with
`K K⁻¹ = I` on the plane to `1e−15`, edge probabilities summing to 1 at a
vertex, and the genus-1 class ratios reproduced (0.034287413 / 0.130972461 /
0.500293948 against 0.034287415 / 0.130972494 / 0.500294179). Same-class
height-difference laws are computed exactly with the determinant method
(`gas_g3_laws.pkl`). They are symmetric to `1e−16`, agree between x- and
y-paths to `1e−6`, and saturate in the separation.

**Question tested:** is the local law in facet k built from the period matrix,
as at genus 1 (class laws = self-differences of `DG(b, s)` with `b = Im B`)?
**Answer: not in that form.** Fitting each of the 8 class laws per hole as a
self-difference of `DG(b, s)` gives `b` near `Im B_kk` (hole↔oval
0↔2, 1↔1, 2↔0):

| hole | `Im B_kk` | fitted `b` over the 8 classes |
|---|---|---|
| 0 | 0.640 | 0.607 – 0.673 |
| 1 | 0.834 | 0.733 – 0.990 |
| 2 | 0.634 | 0.607 – 0.671 |

But the fit is not exact (the third ratio misses by factors 0.36–2.9), the
shifts are not simple fractions, and `b` varies across classes. So the clean
genus-1 identity does not carry over as "each class is a self-difference of a
1D `DG(Im B_kk, s)`". The clustering near `Im B_kk` is real but may only
reflect the facet's overall fluctuation scale. A subtler form (marginals of
the 3D theta law, correlated classes) cannot be tested without more
structure: three ratios per class against three free shift parameters.

### Genericity of quasi-periodicity (Nov 27): proof sketch

**Claim.** Let k, ℓ ≥ 2. For Lebesgue-a.e. positive k×ℓ-periodic weights, the
Berggren–Nicoletti shift `e^{(kN)}` (their (19)) is not eventually periodic in
N. Equivalently, the velocity `v = u(D|_C)`, with
`D = k·D_{q0} − ℓ·D_{p0}` (toric boundary divisors of the sides `w = 0` and
`z = 0`), has infinite order in `J(C)`.

1. *D is non-torsion in Cl(X_N).* Principal toric divisors are
   `Σ_ρ ⟨m, u_ρ⟩ D_ρ`. Since D has zero coefficient on `D_{p∞}` and `D_{q∞}`,
   `nD` principal forces `⟨m, u_{p∞}⟩ = ⟨m, u_{q∞}⟩ = 0`, so `m = 0` (the two
   rays are independent), so `nD = 0`, impossible. Some multiple `n₀D` is
   Cartier; set `L = O(n₀D)`.
2. *Restriction to a generic curve.* Since N has an interior point
   (`(k−1)(ℓ−1) ≥ 1`), George–Inchiostro Thm 4.7 (arXiv:1909.12896) gives: every
   non-trivial line bundle on X_N restricts non-trivially to a generic spectral
   curve. Apply it to `L^m` for each m ≥ 1. `deg L^m|_C = 0`, so
   `L^m|_C ≅ O_C ⇔ h⁰(L^m|_C) ≥ 1`, a Zariski-closed condition by
   semicontinuity, and proper by Thm 4.7. So `Z_m = {C : L^m|_C ≅ O_C}` is a
   proper Zariski-closed subset of the linear system.
3. *From complex-generic to almost every positive weight.* The map from
   weights to the coefficients of `P = det K(z,w)` is polynomial. Its image on
   positive weights is the set of Harnack curves with polygon N
   (Kenyon–Okounkov 2006), which has non-empty interior in the real coefficient
   space (modulo the torus action). So the preimage of each `Z_m` is a proper
   real-algebraic subset of weight space, hence Lebesgue-null. The countable
   union over m is null. Off it, `u(D|_C)` has infinite order, so `N·v` never
   repeats mod `Z^g`.

*Status.* A short corollary of George–Inchiostro plus KO surjectivity. Likely
folklore, not a headline. Not covered: density of the orbit in `(R/Z)^g` (the
real condition `m·v ∈ Z` is not algebraic, so it would need an analytic
argument). To check before claiming anything: the exact identification of BN's
(19) divisor with the toric `D` for their polygon, including merged-angle
cases, where sides have lattice length > 1.

**Density (Nov 27, numerical).** At configuration A, the Jacobian of `v` with
respect to the 16 weights (`code/velocity_jacobian.py`; 6 random directions,
step 1e−4) has singular values 0.379, 0.048, 0.025, so it has full rank 3.
Since `v` is real-analytic on a connected parameter set, each condition
`m·v ≡ m₀` with `(m₀, m) ≠ 0` fails on an open set and so holds only on a null
set. Hence for a.e. weights in this family, `{N v}` is equidistributed in
`(R/Z)³`, not merely non-periodic. The rank is certified only numerically and
only at one point. A proof for all k×ℓ would need KAM-type
(Rüssmann) non-degeneracy of the frequency map, which I don't have.
`v` is NOT an affine function of the hole Ronkin constants (fit residual 0.08).

## 8. The calculator (`code/bn_calc.py`, Nov 27)

`compute(WU, WV)` takes 2×L periodic weights (L even: odd L breaks the bipartite
colouring of the torus) and returns the genus, branch points, `Im B`, the
velocity `v`, the KO divisor image `S_j` of every white vertex, and the shift
constant, with `shift(out, n)` giving e(n) for the validated colour class.
Branch points come from the polynomial roots of the discriminant, read off by
FFT. The grid scan in `hyper_curve` misses roots at genus 5. Divisor points
are found on each compact oval, parametrised as a closed loop.

Every call runs self-checks: the KO lattice residual (divisor differences
between white vertices must be angle combinations), and how well each divisor
point actually zeroes the adjugate column.

| case | genus | result | KO residual |
|---|---|---|---|
| Johansson a = 0.7 (2×2) | 1 | `Im B = 0.77273766`, `v = 1/2` per 2 sizes, e(4N) = 1/4 = BN Cor. 4.17 | 2e−9 |
| config A (2×4) | 3 | reproduces §7.2: shift `(0.1178, 0.2055, 0.7896)` | 3e−9 |
| random 2×6 | 5 | `diag Im B = (0.526, 0.620, 0.893, 0.669, 0.368)` | 7e−9 |

Genus 1 reproduces his own Corollary 4.17 value with nothing tuned. Genus 5
passes the internal checks but has **not** been compared with samples: the
sampler and facet detector are hard-coded to 2×4 with three facets.

### 8.1 General k×ℓ period matrix (`code/gen_curve.py`, Nov 27)

This works for any mu × mv weights, not just the hyperelliptic 2×L case. It
uses only that the curve is Harnack.
* **A-periods:** the compact real ovals are the real lifts of the amoeba-hole
  boundaries, parametrised by the polar angle about the hole centre. The
  integrand is periodic, so the trapezoid rule is spectral.
* **B-periods** via Leray: `∫_{T_x} η − ∫_{T_x0} η = 2πi ∫_{B_j} Res η` for x in
  hole j and x0 in an unbounded component. Torus integrals are spectral too.
* `B = Ω_B Ω_A⁻¹`.
* The amoeba hole finder uses all w-roots (the old `hole_tune2.components`
  assumed a w-quadratic).

| case | check | result |
|---|---|---|
| config A (2×4, genus 3) | vs real-axis quadrature (`hyper_g3`) | identical to 6 printed digits, off-diagonals included |
| random 4×4 (genus 5, **not hyperelliptic**) | symmetry of B | `7e−14` |
| | Re B | `1e−17` |
| | Im B | positive definite, eigenvalues 0.31–1.03 |
| | moved hole centres, other x0, N = 256 → 512 | `3e−13` |

Symmetry is a genuine test: A and B come from unrelated integrals (real oval
traces against torus averages), and nothing forces their quotient to be
symmetric unless both are right. Weights: `code/g44_weights.npy`.

Next for the general calculator: Abel images of the angles (velocity), by
integrating along the outer real arcs between tentacles, and the KO divisor
via the adjugate on the real ovals.

### 8.2 General velocity (Nov 27)

`gen_curve.velocity`: `Re u(D)` for `D = Σ_sides ±(points on that side)`, signs
alternating around the Newton polygon (domino shuffling, cf. George–Inchiostro
Ex. 4.10), computed entirely from torus means of `z^m/P`:
* the jump of the mean across a tentacle is the residue of `ω_m` there, which
  fixes the third-kind differential with the required residues;
* the mean on a hole minus the mean on an unbounded component is its
  `B`-period divided by 2πi;
* the `A`-period normalisation comes from the same oval traces as `Im B`.

Unbounded components come from the tentacle asymptotics (`<x, e> = log|t_r|`,
`t_r` the roots of the side polynomial) at R = 14. Each representative is
certified by its Ronkin gradient being the expected boundary lattice point.
Holes are certified the same way, which filters out spurious grid components.

* **2×4 config A:** `v = (0.285312, 0.415471, 0.285589)`. This is identical to
  6 digits to the hyperelliptic real-axis route (`−2u(0₊)`) and to the
  measured drift; the overall sign was calibrated here.
* **4×4, genus 5 (non-hyperelliptic):**
  `v = (0.6027, 0.2636, 0.9124, 0.2100, 0.6300)`, with `Im u(D) = 0` exactly
  and all 8 unbounded components certified.

**Unverified convention:** with two points per side (4×4), whether each point
carries coefficient ±1 or ±1/2 per two sizes depends on how many zig-zag steps
shuffling moves per size (GI's `ψ(ρ)/|E_ρ|`). At 2×4 every side has one point,
so that case cannot tell them apart. Settling it needs a 4×4 sampling run.

**Convention settled by sampling (Nov 27, 4×4 genus 5).** `g44_drift.py` and
`g44_fit.py` sample n = 100…112 (even) at K = 3000, average over four visible
gas facets, and fit the 5-dimensional discrete Gaussian with the computed
`Im B`, marginalising over the fifth, invisible facet. Facets are matched to
holes by Ronkin gradient against facet slope; the `(a,b) → (−b,−a)` map wins
by ≥ 400 nats over the other three. Per-size shifts, minus `(n/2)(v/2)`, are
constant within each class of n mod 4 (e.g. 0.386 / 0.379 / 0.401 / 0.371),
with a different constant per class: another alignment-class offset, like the
colour classes at 2×4. The advance over **4 sizes**:

| | facet ↔ hole | measured | predicted `Re u(D)`, ±1 per point |
|---|---|---|---|
| right | 3 | 0.2084 | 0.2100 |
| top | 0 | 0.6363 | 0.6027 |
| bottom | 4 | 0.5853 | 0.6300 |
| centre | 2 | 0.9086 | 0.9124 |

So `e(n + 2|E|) − e(n) = Re u(D)`, with D carrying ±1 per point at infinity
(|E| = points per side: 1 at 2×4, 2 here). Equivalently, the coefficient is
±1/|E| per point per two sizes, as in George–Inchiostro's `ψ/|E|`. Two facets
agree to 0.002–0.004. Top and bottom (the smallest facets, 465 faces) are off
by 0.03–0.05, plausibly finite size, not checked. **This is the first check of
the general (non-hyperelliptic) curve route against the dimer model itself.**

## 9. Alignment offsets: one table (Nov 28)

`code/bn_tool.py` is the single entry point: `theorem12(WU, WV)` returns the
genus, holes with their Ronkin gradients, B, the velocity and its period
(2 × points per side), and self-checks. It does not return the absolute shift
constant, because that is where the following goes unexplained.

After the drift predicted from the curve is removed, the shift that remains
depends on how the weights line up with the diamond:

| model | genus | classes | measured constant per class | difference | status |
|---|---|---|---|---|---|
| config A, 2×4 | 3 | n odd / n even (colour swap) | odd (0.1169, 0.2056, 0.7923); even (0.3417, 0.0037, 0.0386) | (0.2248, 0.7981, 0.2463) | odd = `S0 − A/2` from the KO divisor to ≤2.4σ (C to ≤1σ); even matches no divisor image, black-vertex divisor, reflection, or lattice shift (best > 6σ, joint A+C) |
| config C, 2×4 | 3 | n odd / n even | odd (0.1901, 0.1788, 0.7704); even (0.7979, 0.0191, 0.5135) | (0.6078, 0.8403, 0.7431) | as A |
| config A, n = 96 fixed | 3 | weights translated by (0,2), (1,1) (colour kept) | change (0.495, −0.012, 0.482), (0.748, 0.474, 0.217) | — | = KO torsion (1/2,0,1/2), (3/4,1/2,1/4) |
| | | translated by (1,0) (colour swapped) | change (0.769, 0.190, 0.737) | — | non-lattice; equals the odd/even difference |
| random 4×4 | 5 | n ≡ 0 / n ≡ 2 mod 4 (facets ↔ holes 3, 0, 4, 2) | (0.384, 0.999, 0.910, 0.627); (0.151, 0.135, 0.063, 0.824) | (−0.233, 0.136, 0.153, 0.197) ± (0.007, 0.025, 0.038, 0.020) | unexplained; n → n+2 keeps colour here, so KO predicts an angle combination, not yet tested |

What is solid: the scale (`Im B`) and the velocity are predicted from the curve
in every case. Colour-preserving re-alignments behave exactly as
Kenyon–Okounkov say. The offsets that remain are reproducible to ~0.01 and
depend on the weights.

### 9.1 The genus-5 mod-4 offset is a Fock translation (Nov 28)

`gen_curve.abel_infinity_map` gives `Re u(Σ ε_k p_k)` for any degree-0
divisor at infinity, as a matrix L. Its `ε_alt` row reproduces the velocity
exactly.

*Points ↔ zig-zags.* Each tentacle position `log|t_r|` equals ± the log
alternating weight product along one diagonal edge line, to 5 digits. Lines
`u − v = c` give sides 1 (c even) and 3 (c odd); lines `u + v = c` give sides
2 (c even) and 0 (c odd). Tentacle order within each side: side 0 [c1, c3],
side 1 [c0, c2], side 2 [c2, c0], side 3 [c3, c1].

*Two-step increments.* Measured: `a₁ = e(n+2) − e(n)` for n ≡ 0 and
`a₂` for n ≡ 2 (mod 4), with `a₁ + a₂ = v`. Hypothesis (Fock / George–Inchiostro):
each increment is `Re u` of a half divisor, one point per side with the
alternating sign, the two increments taking complementary halves. Of the 32
complementary assignments:

| assignment for a₁ | χ² over 8 numbers, 0 parameters |
|---|---|
| u−v lines {0,1}, u+v lines {2,3} | 24.6 |
| u−v {1,2}, u+v {2,3} | 24.8 |
| next | 86.4 |
| … | 138 to > 4000 |

The errors are statistical only; the largest residual, 3.5σ, is on the small
top facet, where finite-size error was already 0.03. A diamond corner moving
by 2 crosses two *consecutive* lines of each family, so both leading
candidates are geometrically allowed. Only the first has both windows starting
on the same parity, as a corner point `(u₀, v₀)` forces (u₀ − v₀ ≡ u₀ + v₀
mod 2). That argument is informal; I haven't derived the corner windows from
the actual diamond.

**Read:** at genus 5 the n mod 4 offset is not new physics. It is the
Fock/KO translation by the zig-zags the corner crosses, colour preserving, so
an angle combination. It contrasts with genus 3, where the n-parity step swaps
colour. Under Fock's discrete Abel map a colour change shifts the divisor by
a degree-2 class, `ν(α) + ν(β)`, which is outside the degree-0 lattice tested
in §7.2. That fits with the even class there resisting every lattice
explanation. The remaining open item is now sharp: **the colour-swapped
alignment.**

### 9.2 Colour swap: not a Fock shift either (Nov 28)

At 2×4 there is one point per side, and each is one of `∞±, 0±`. So any Fock
discrete-Abel shift from crossing edges, of degree 0 or degree 2
(`ν(α) + ν(β)` for a colour change), has Abel image in `span{A, B}` plus the
half-period constants (Riemann constant, spin-structure changes). Those are
exactly the candidates already excluded in §7.2. Also excluded now: the
even-class gap `Γ = o_even − o_odd` as `α·P(S0) + (mA + nB)/den + quarters`
with `α ∈ {±1/2, ±3/2}`, any permutation P, `den ≤ 8`, jointly on A and C
(1.3M candidates, best 21σ). Together with §7.2's `α ∈ {±1, ±2}` and the
black-vertex and reflection tests, Γ is not expressible in the spectral data
`(B, angle images, KO divisor)` by any formula of these forms. The genus-5
mod-4 offset, which keeps colours, is (§9.1). **So the open item is specific:
with a black corner, the shift is offset from the white-corner formula by a
reproducible, weight-dependent amount that standard spectral data (as tested)
does not produce.** Either the black-corner case brings in an ingredient
beyond (curve, divisor, angles), or our map from his conventions to the
sampler's colours is off in a way none of these tests sees.

### 9.3 Correction: our genus-3 and genus-5 models are outside Theorem 1.2's hypotheses (Nov 28)

BN index weights by `(a, b)` with black `b_{a,b}` joined to white
`w_{a,b}, w_{a−1,b}, w_{a,b−1}, w_{a−1,b−1}`. In the sampler's diagonal
coordinates this is `(u, v) = (a + b, b − a)` (checked edge by edge: γ ↔ u-edge
at `(a+b, b−a)`, β ↔ u-edge at `(a+b+1, b−a)`, α ↔ v-edge at `(a+b+1, b−a)`,
and the "−1" ↔ v-edge below, to be gauged to 1). BN's periods `a → a+ℓ`,
`b → b+k` are the diagonal vectors `(ℓ, −ℓ)` and `(k, k)`. So weights with
rectangular diagonal periods (2, 4), like configs A and C, need k = ℓ = 4 in
BN's frame, where Assumption 2.4 demands genus (k−1)(ℓ−1) = 9. Our curve has
genus 3: viewed in BN's frame it is a degenerate cover (an 8×8 diagonal domain
gives nominal genus 18 against a true genus of 3). Same for the 4×4 model
(nominal 9, true 5). Only Johansson's 2×2 (BN's §4.6, genus 1 = (2−1)(2−1))
is genuinely covered.

**Consequences.**
1. Earlier wording ("even n are the sizes his theorem covers", §7.2 and the
   drafted emails) is wrong: neither class of our genus-3 model satisfies his
   hypotheses.
2. A mechanism for the colour-class offset suggests itself. In BN's frame the
   spectral curve is a cover, with components exchanged by the characters of
   (true period lattice)/(BN lattice). A colour-swapping translation is one of
   those characters, so it can move the shift by an amount that the true
   curve's spectral data alone, all we tested, cannot produce. This is a
   hypothesis, not checked.
3. The clean test of Theorem 1.2 itself needs BN-generic weights, i.e. a
   period lattice that is rectangular in BN's frame (rotated 45° from ours).
   That means implementing the curve in BN's coordinates (their K, eq. (9)).
   The sampler already accepts any superlattice weight array.

### 9.4 A model inside Theorem 1.2's hypotheses: BN-generic 2×3, genus 2 (Nov 28)

`code/bn_frame.py` builds BN's own torus Kasteleyn matrix (their eq. (9):
γ, α, β, −1 at each white vertex; z wraps a, w wraps b) and writes the same
weights into the sampler's diagonal coordinates on a rectangular 12×12
superlattice. Checks:
* on the §4.6 weights the polynomial is coefficient-for-coefficient their
  (101), and B = 0.7727376617;
* the sampler matches exact Kasteleyn probabilities (rms z = 1.08).

**Bug fixed** in `gen_curve.period_matrix`: the outside reference point was
hard-wired at (0, +8) in log coordinates, which for a rectangular Newton
polygon lies on a tentacle, so §4.6 came out 0.7576. It now uses a certified
corner region. Earlier models (rhombus polygons) were unaffected; config A
re-verified.

Weights: `code/bn23_t20_weights.npy` (seed 7, draw 20). Genus 2, both facets
visible. `Im B = [[0.7095, 0.1968], [0.1968, 0.6920]]`. Newton polygon: the
2×3 rectangle. Velocity from BN (19), `N(k Σu(q0) − ℓ Σu(p0))` with sides
matched by point count: `v₆ = (0.97687, 0.97693)` per 6 sizes.

Sizes 90–113, K = 3000 each, 2-D fits with `Im B`:

* **Velocity:** `e(n+12) − e(n)` is the same for all 12 residues (R ≥ 0.99):
  mean `(0.0508, 0.0443)` against `−2v₆ = (0.0463, 0.0461)`. So the
  theorem's velocity holds in a model that satisfies its hypotheses, up to an
  overall sign convention.
* **Alignment classes:** after removing the drift, the shift depends on
  n mod 12, which is the alignment period of the sampler's centred diamond
  against BN's lattice, not 6. All 12 class offsets reproduce across the two
  cycles to 0.00–0.05. In BN's frame each of our sizes is a BN diamond with
  the weights translated by an n-dependent vector, so these offsets are the
  translation (Fock) terms. Testing them against zig-zag crossings, including
  the colour-changing odd steps, is the next step.

### 9.5 Genus 2, BN-generic: alignment made explicit (Nov 28)

* **Mapping confirmed.** The sampler's centred diamond of size n is BN's
  size-n diamond translated by `τ_n = (1 − n, 1)` (diagonal coordinates).
  Re-running n = 90, 96, 102, 108 with the weights shifted by −τ_n (so the
  sampler sees BN's fixed-corner alignment, `code/bn23_aligned.py`), the
  increments are (0.009, 0.010), (0.029, 0.032), (0.033, 0.017) against
  `−v₆ = (0.023, 0.023)`. The period-12 alternation is gone. **At BN's own
  sizes and alignment, Theorem 1.2's velocity holds.**
* **The translation term, isolated.** `T(n) = e_centred(n) − e_aligned(n)` is
  (0.002, 0.993) and (0.007, 0.998), i.e. 0, for the two sizes where τ_n is a
  BN period. It is (0.311, 0.516) and (0.344, 0.544) for the two where τ_n is
  one step in b (w₀₀ → w₀₁).
* **Two independent routes agree on the KO divisor difference.**
  `S(w₀₁) − S(w₀₀) = (0.5588, 0.3886)`, from adjugate zeros on the ovals
  (`gen_curve.oval_divisor_images`), equals the Fock zig-zag crossing sum
  computed from line monodromies (lines ↔ tentacles matched to 4 digits).
* **But T is not ± that difference alone.** Adding the change of BN's angle
  labels in their (18), `e^{(0)} = e_{w₀₀} + u(q₀,₁) − u(p₀,k)`, which depend on
  which zig-zag sits at the corner, gives `T = −(S(w₀₁) − S(w₀₀)) + u(ν(A₂) −
  ν(A₄))` = (0.346, 0.520), within (0.019, 0.010) of the mean measured T. Two
  of 32 structured candidates (pairs of points on one side × signs) fit at this
  level; the other is `−ΔS − u(ν(A₁) − ν(A₃))`. Suggestive, not yet a derivation
  of which labels move.

**Reading.** In a model inside his hypotheses: his formula at his alignment is
confirmed for the velocity. Every alignment effect we see is the
discrete-Abel / angle-label bookkeeping of where w₀₀ sits. No anomaly survives
that we can't attribute to alignment. Remaining work: derive the label shift
from BN's (18) instead of selecting it, then redo the odd sizes (colour-swapped
corners), which lie outside his theorem (sizes ≠ kℓN) anyway.

**Deriving the label shift (Nov 28, partial).** From (18) and (20): for weights
translated so that w₀₀ lands on the original vertex v,
`t' − t = −(u(D_v) − u(D_{w₀₀})) − Δ[u(p₀,ₖ)] + Δ[u(q₀,₁)] + Δ[u(p∞,₁)]`,
where only the labels that shift under the translation contribute (the base
change of p∞,₁ cancels; t is base-point free). Shifting b by one should
relabel the k = 2 points (my 2-point sides, B lines). That version misses by
≥ 0.08 for every sign choice. Relabelling one step along a 3-point side (A
lines c → c+2) instead fits to 0.019 / 0.023, the best 2 of 72 candidates.
So the KO part is solid, but which angle labels move under a translation in
BN's indexing (BB23 Prop. 5.4's mod-k / mod-ℓ conventions) is not pinned down
here. With only two sizes of the shifted class, 0.03 apart, the data cannot
force it either.

### 9.6 Deliberate translations at BN sizes (Nov 28)

The genus-2 weights were shifted by BN lattice steps
(Δa, Δb) = (1,0), (2,0), (0,1), (1,1), (2,1), at n = 96 and 102, K = 3000
(`bn23_aligned.py` extra args, `bn23_shiftfit.py`). Measured
`T = e(shifted) − e(aligned)`:
(0.606, 0.301), (0.166, 0.598), (0.278, 0.518), (0.014, 0.866), (0.552, 0.220).
Size-to-size spread is 0.004–0.03, except (0,1) and (2,1) in the first
component (0.09, 0.18).

Theory implemented from BB23 §5.4, exactly as written there: train-tracks are
the zig-zag lines, oriented with black on the right; crossing a track from its
left to its right adds `u(a_T)`. Under a weight translation, t moves by the
discrete Abel map of BN's base **face**, `d(f₀ + τ) − d(f₀)`
(`code/bn23_fock.py`). Internal checks pass: the result is path-independent,
and BN periods give 0.

**Result: partial.** No choice of base face, sign, or translation direction
(576 hypotheses) fits all five. Best rms is 0.095. (1,0) and (1,1) fit to
0.02–0.06, but (2,0), (0,1), (2,1) are off by about (−0.12 to −0.18,
−0.03 to −0.09). The vertex version (KO divisor difference alone) shows the
same split: (1,0) and (1,1) to ≤ 0.06, the other three off by roughly a common
`c* ≈ (−0.18, −0.08)`. Second component ≈ −u of the 2-point-side pair
(0.077), first component off by 0.04. Not explained. Candidates: a convention
slip in how the sampler translation maps to BN's (a, b), whether BN's (18)
labels move under a-steps as well as b-steps, or measurement systematics in
the multi-modal fits (the two noisy cases). The velocity result (§9.5) does
not depend on any of this.

## 10. Nicoletti's §4.5 suggestion: shift vs the expansion (100)

* Reduction: expanding (100) to second order in δ gives a discrete Gaussian whose scale is F2'' and whose
  constant shift is −F1'(0)/F2''(0). Theorem 1.2 covers only centred moments, so the non-circular content
  of (100) is the UNcentred mean: the Gaussian centre in raw height units should be smooth (linear) in n,
  i.e. E[x_n] − p̃(e_n) linear in n, with p̃(e) = E_DG(e)[m] − e.
* Symmetric 2×2 (f1_sym22_mean.py, exact Kasteleyn): E[h] at the centre is pinned by the 180° symmetry
  (equals ±n to 1e-10 for both alignments), so this model cannot test F1.
* Genus-2 BN model, 3000 samples × n = 90..113 (f1_mean_test.py, f1_scan.py), shared slope + intercept per n mod 6:
  raw means χ² 31210; minus p̃ (prediction) 8499; wrong-sign controls 40.8k–83k (dof 34).
  The prediction removes about half the oscillation amplitude (rms 0.12 → 0.063) with the right sign only, but residuals stay
  ~10σ. Not a confirmation; suspected cause: local gas offsets of the averaging window that drift with n.
* Exact means (f1_ad.py): forward-mode derivative of log Z through the urban-renewal descent (all-positive, stable;
  sparse-LU Kasteleyn loses digits by n=40). Validated against dense Kasteleyn (n=24) and the 3000-sample means (n=90).
  With exact means the n=90..113 residual is unchanged (rms 0.062): it is not sampling noise.
* One alignment class n = 96+12j, j=0..12 (f1_ad12.py, 12x12 window moving with the facet), line + p̃(e0+jΔ):
  line only rms 0.0625; theory Δ=(0.0463,0.0461), best e0=(0.025,0.95): rms 0.039; free Δ: rms 0.037 at an
  unrelated (e0,Δ). Sample-fit e(96) = (0.904,0.067). The phase is not identified by the means: NOT confirmed.
  An O(1) oscillation of ~0.04 in the facet mean remains unexplained by the discrete-Gaussian centre alone.
* C version (f1ad.c + f1_c.py): exact facet means for n = 96..480 step 12 (33 sizes), windows 12/24/48.
  Smooth part (quadratic in n) only: rms 0.090. Adding p̃(e0+jΔ) with theory Δ: rms 0.041, phase e0 ≈ (0.95, 0.15)
  stable across window sizes (sample-fit e(96) = (0.904, 0.067)). Free Δ = (0.047, 0.039), free scale factor 0.95:
  rms 0.036. The residual does NOT decay with n (0.040 / 0.030 / 0.036 over thirds of the range).
  Conclusion: the discrete-Gaussian centre explains ~60% of the O(1) oscillation of the facet mean, with roughly the
  right phase and scale; a persistent ~0.035 oscillation (×4 raw height units) remains.
* The ~0.035 residual was a window artefact: centre = round(0.31 n) jitters with frequency 0.72 ≡ 0.28 per 12 steps,
  exactly the residual's spectral peak. With exactly scaling windows (f1_d.py: centres (n/3, n/4), (-n/3,-n/4)):
  smooth part only rms 0.079; + p̃ with theory Δ: 0.024 at e0=(0.925,0.175); free Δ=(0.0466,0.0402) and scale
  factor 0.895: rms 0.0067 (thirds: 0.004/0.004/0.010). So the discrete-Gaussian centre implied by (100) accounts for
  ~99% of the O(1) oscillation of the uncentred facet mean. Open: Δ_y differs from −2v6 = 0.0461 (samples gave 0.0443),
  scale 10% low, e0 vs sample fit e(96)=(0.904,0.067).
* Longer range (f1_free.py): class 0, n=96..552 (39 sizes); class 6, n=102..474 (32 sizes); window 24.
  Free Δ: class 0 (0.0463, 0.0465), class 6 (0.0492, 0.0467) vs theory −2v6 = (0.0463, 0.0461). The earlier
  Δ_y = 0.040 was a short-range degeneracy. Theory Δ locked: rms 0.011 (class 0), 0.008 (class 6), vs ~0.08 smooth only.
  Phase from the MEANS alone: class 6 e0 = (0.411, 0.792) vs centred-sample fit e(102) = (0.404, 0.776);
  class 0 (0.958, 0.153) vs e(96) = (0.904, 0.067). Scale factor fits 0.82–0.84 in both classes (sub-ranges 0.76 → 0.87,
  rising with n: plausibly finite-size). Basis scan over GL2(Z) (f1_basis.py) prefers no other basis.
* f1big.c (self-contained C: straight-line height paths + AD descent; equals the tree version up to the
  deterministic offset −n/2, checked n=96,108,120) → n up to 1500, classes 0 and 6 (118 + 117 sizes).
  Free Δ = (0.04631, 0.04625) [class 0], (0.04622, 0.04614) [class 6] vs theory (0.0463, 0.0461): velocity confirmed.
  Scale fit 0.83, NOT drifting to 1 (segments 0.862 → 0.828; 0.845 → 0.809). Scale scan: κ=1 rms 0.027, κ=0.83 0.013.
* The κ≠1 is a second term: with κ=1 the residual (rms 0.027/0.024) is a periodic function of the SAME shift:
  blind single-frequency scan peaks at 0.0458–0.0463 per 12 sizes (e's frequency); 3 harmonics at 0.0463 leave
  0.0046/0.0044 vs random-frequency controls median 0.027, 1st percentile 0.012.
  => E[facet mean] = smooth(n) + mean_DG(e_n) − e_n + g(e_n), with g periodic in e, amplitude ~0.025 lattice units
  (~25% of the DG term). (100) at second order gives only the DG term; g is the target for F1 / lower-order terms.
  (The trajectory e_n is nearly the diagonal line, so g is only seen along it.)
* RETRACTION of g(e): the (n/3,n/4) windows were not inside the facets. Scan at n=600 (scan600.txt) of |∇E[h]|:
  facets show a constant gradient (integer slope per fundamental domain, as BN say), plateau around ±(n/4,n/4);
  the earlier windows sat at the facet edge. Fitting a free 2x2 response matrix K there gave K ≈ [[0.96,-0.12],[0.08,0.61]]
  — the harmonic functions f_i at the window, as BN's decomposition h ≈ GFF + Σ Z_i f_i predicts.
* Windows at ±(n/4, n/4) (runbig2.sh; big2_c0/c6, n to 1500): K = [[1.009,-0.012],[0.031,0.970]] (c0),
  [[0.990,-0.020],[0.005,0.993]] (c6); scale 0.995 / 0.997; theory Δ locked rms 0.0022 / 0.0015 vs smooth-only
  0.118 / 0.093; free Δ (0.04627,0.04616) / (0.04626,0.04615). Phases: c6 (0.417,0.805) vs sample-fit (0.404,0.776).
  => Inside the facets, E[facet height] = smooth(n) + mean_DG(e_n; −B⁻¹) exactly to ~1.5% of the oscillation amplitude,
  with no free shape parameter: the heuristic (100) at second order is confirmed for the uncentred mean.

### 10.1 Translation terms resolved with exact means (resolves §9.6)
Exact facet means (f1_T.py: class 0, BN-aligned weights translated by the five BN steps, n=96..696, 51 sizes each;
f1_Tfit.py phases with theory Δ, rms 0.002–0.003 per fit). Measured T = e0(shifted) − e0(aligned), window order (f1,f2):
(1,0) (0.2913,0.6292); (2,0) (0.6300,0.2909); (0,1) (0.5589,0.3879); (1,1) (0.8489,0.0161); (2,1) (0.1895,0.6793).
The sample-based values of §9.6 were off by ~(0.11–0.13, 0.03–0.04) in exactly the three "failing" cases: the common
offset c* was a fitting systematic of the multimodal sample fits, plus a component swap (bn23_shiftfit used perm (1,0)).
(0,1) equals the KO divisor difference S(w01)−S(w00) = (0.5588,0.3886) to 1e-3. Additivity: T(1,1)=T(1,0)+T(0,1),
T(2,1)=T(2,0)+T(0,1) to 1e-3.
**BB23 §5.4 Fock face discrete Abel map, as implemented in bn23_fock.py, fits all five: rms 0.0006, max 0.0014**
(f1_Tfock.py; sign −1, translation sign −1, base face in the orbit of (0,6) — 12 equivalent faces of 576 hypotheses;
next-best distinct hypothesis rms 0.025). So t moves under weight translations exactly by the discrete Abel map of
BN's base face, with BB23's train-track rules: the angle-label question of §9.5–9.6 is settled numerically.

### 10.2 All twelve size classes (exact means, centred weights; run12.sh, f1_classes.py)
Phases e_c(96+r), r=0..11, each from 31 sizes. Using the §10.1 rule to undo the alignment translation
ex = (n−1, −1) (centred = BN-aligned diamond translated by −τ_n), the inferred aligned phases satisfy, for EVEN n,
e_a(n+6) − e_a(n) = (0.0230,0.0219), (0.0233,0.0237), (0.0228,0.0223) for r = 0,2,4, vs −v6 = (0.0231,0.0231),
and e_a(96) = (0.3943,0.7786) reproduces the directly measured aligned phase (0.3945,0.7796).
So for every even size the shift is BN's velocity plus the discrete-Abel translation of the alignment, including sizes
that are not multiples of kℓ = 6 (residues 2 and 4 mod 6), each residue mod 6 carrying its own constant.
ODD sizes fail: e_a(n+6) − e_a(n) = −v6 ± X with X ≈ (−0.05, −0.25), sign alternating (r = 1,5 vs 3);
no choice of base face/sign removes it (best rms 0.055). Odd sizes swap the corner colour and lie outside BN's setup.

### 10.3 Absolute t from spectral data (attempt; not matched)
abs_curve.py / abs_curve_setup.py / abs_abel.py / abs_run.py / abs_t.py. Absolute Re u(P) from a tentacle point at
infinity, by integrating the normalised forms along w-plane paths with z continued by Newton (paths agree to 1e-7).
Validation: u(D_w01) − u(D_w00) = (0.5588, 0.3878) (KO difference / measured T(0,1) ✓); tentacle difference
u(p8) − u(p7) = −L(e8 − e7) to 1e-3 ✓; V_th = u(2Σq0 − 3Σp0) = (0.02313, 0.02307) = measured per-6 velocity ✓.
Prediction e(96) = 16 V + Δ − u(D_w00) + u(q0,1) − u(p0,k) (base p∞,1), scanned over label choices
(p∞,1 ∈ 2, q0,1 ∈ 3, p0,k ∈ 2), Re Δ ∈ {0,½}², height sign, facet order (384 hypotheses; ×6 alignment steps = 2304):
best max error 0.017 vs measured (0.3945, 0.7796) — not significant, no hypothesis at the 0.002 precision of the data.
Unresolved: BN's labelling of q0,1 / p0,k / p∞,1 on the tentacles, Re Δ for this basis, which index of bn_K is the
white vertex, and the exact BN alignment of the "aligned" weights. Relative statements (§10, 10.1, 10.2) do not depend on these.

### 10.4 Absolute shift, fit-free: MATCHED (supersedes the negative result of 10.3)
Three missing conventions, each fixed independently of the genus-2 data:
1. **Labels** from the block structure of bn_K (index 1 ↔ block 0): q0,i at z=0 has w = Π_j γ_{j,i}/Π_j α_{j,i};
   p0,j at w=0 has |z| = Π_i γ_{j,i}; p∞,j at w=∞ has z = Π_i α_{j,i}/Π_i β_{j,i}. Genus 2: p∞,1 = tentacle 8,
   q0,1 = tentacle 0, p0,k = tentacle 3.
2. **Genus-1 calibration** (g1_*.py, g1b_*.py: two random BN-generic k=ℓ=2 models, exact facet means n=96..1200,
   fitted phases 0.5495 / 0.1340, velocities match theory): with the rule in (1), D from row deletion at w00 and Δ = ½,
   predictions 0.5503 / 0.1316 (errors 0.0008 / 0.0024). The rule picks out exactly the best hypothesis of the blind
   64-way scan in each model, although the labels differ between the two models (lab_rule.py).
3. **Riemann constants** in genus 2 are not half-integers: Fay's formula K_j = (1+B_jj)/2 − Σ_{l≠j} ∮_{A_l} ω_l u_j,
   with u_j continued along A_l from the absolutely computed divisor point (riemann_const.py): Re K = (0.55314, 0.15033),
   base p∞,1; BN's Δ = −K (consistent with genus 1, where K ≡ Δ ≡ ½).
**Result (abs_final.py):** e(96) = N V + Δ − u(D_w00) + u(q0,1) − u(p0,k) = (0.3961, 0.7795) vs measured (0.3945, 0.7796).
No parameters fitted. Class 6 (n=102): predicted e + V = (0.4192, 0.8026) vs measured (0.4173, 0.8006).

### 10.5 Odd sizes (attack; still open, sharper)
* Odd classes fit the velocity as well as even ones (phase-fit rms 0.002–0.004, same +Δ).
* The anomaly is a dependence on n mod 4: after the §10.1 Fock correction, e_a(n+6) − e_a(n) = −v6 + X for n ≡ 1 (mod 4)
  and −v6 − X for n ≡ 3, X = (0.051, 0.247) (residues 1 and 5 agree to 1e-3).
* Not a translation-convention issue: shifting the odd-size translation ex by any (α,β) ∈ [−3,3]² leaves the misfit at
  exactly 0.055 (odd_shift.py). Even sizes with α=β=0: 0.0006.
* Vertex form e = (n/6)V + C_colour ∓ u(D_corner) with absolute KO divisors of all 12 vertices (abs_allv.py) fails for
  every corner choice (best rms 0.16; odd_test.py).
* X is not a single tentacle difference, half-difference, or KO divisor difference (best of 890 candidates 0.021; odd_X.py).
* Fixed the range bug in f1_big_fit.pt (phase reduced mod 1); the §10 numbers are unchanged.
* Colour-swapped reading (odd_T.py): reversing the train-track orientation / sign of the Fock map, any base face,
  either velocity sign: misfit stays 0.0550. Allowing the alignment translation to depend on n mod 4
  (independent shifts in [−4,4]² for n≡1 and n≡3, 6561 combinations; odd_T2.py): best 0.05495, i.e. X is not in the
  group of translation (Fock) terms at all. Odd sizes carry a genuinely non-translational O(1) shift term.

### 10.6 One-step law for every size; the odd-size "anomaly" retracted
Theory: Boutillier–de Tilière Thm 16 (arXiv 2405.20284) reduces A_n to A_{n−1} removing one train-track pair, with the
discrete Abel map base moving by β_1 − δ_1; their K^{-1} theta argument is p = Σ_{j≤n}(δ_j − β_j) − t − d(0). So at a
FIXED corner the shift should move by one angle difference per size: e(n+1) − e(n) = u(one q-type point) − u(one p-type point),
cycling with period ℓ = 3 and k = 2.
Test (run_al.sh, step_theory2.py): exact facet means for BN-aligned (corner-fixed) weights, every size n = 96..107 (+12j, 31
sizes each). Phases: e(n+6) − e(n) = (0.0235, 0.0233) for ALL twelve residues, odd included. One-step rule
  e(n+1) − e(n) = u(q∞,σ(n mod 3)) − u(p0,(n mod 2)),  q∞ order (tentacles 4,6,5) for n ≡ 0,1,2 mod 3, p0 = (2,3) for n even/odd,
fits all 11 single steps to rms 0.0022 (max 0.0047); next distinct hypothesis 0.0107 (≈ 200 tested). Six steps sum to BN's V.
e(96) aligned = (0.3938, 0.7773), consistent with the fit-free prediction (0.3961, 0.7795) of §10.4.
**Retraction:** the odd-size term X of §10.5 is an artefact of converting centred → aligned phases with the Fock face map for
translations of odd parity (colour-swapping translations, ex = (n−1,−1) with n odd), where that map does not apply.
Corner-fixed diamonds of odd size obey BN's velocity and the one-step law exactly like even ones.
Open: the block-structure formula for the q∞,i labels (no simple product of α,β,γ matched; order fixed empirically).
* **q∞ labels derived (zig-zag monodromies).** The four strand types of bn_K's lattice — (γ,α), (α,β), (−1,γ), (β,−1) —
  have monodromies Π_jγ_{j,i}/Π_jα_{j,i} (q0,i, z=0), Π_iα_{j,i}/Π_iβ_{j,i} (p∞,j), Π_iγ_{j,i} (p0,j) and
  Π_jβ_{j,i} (q∞,i: w = 1/Π_jβ_{j,i} at z = ∞, converging to 1e-7 as z→∞; the earlier 1e-6 scan missed it at z = 1e6).
  So q∞,i for i = 0,1,2 are tentacles 4, 6, 5 — exactly the order found empirically in the one-step law. In BN labels:
      e(n+1) − e(n) = u(q∞,1+(n mod ℓ)) − u(p0,1+(n mod k)),
  with the absolute offset of §10.4. Every ingredient is now fixed by the weights; nothing is fitted.

### 10.7 Blind test on a second genus-2 model: PASSED
Fresh BN-generic weights (g2b_setup.py, seed 2026, draw 1; Im B = [[0.7072,0.1825],[0.1825,0.6427]]). Prediction written
first (g2b_theory.py: labels from zig-zag monodromies, absolute u(D_w00) from p∞,1, Fay Riemann constants, one-step law),
then exact facet means for BN-aligned weights at all sizes 96..107 (+12j, 31 sizes each; facet windows ±(n/3, n/6)
located by exact-integer-slope test; run_g2b.sh, g2b_fit.py). Component order and sign as in the first model.
**All 12 sizes, odd and even: max |measured − predicted| = 0.0015, rms 0.0006.** No parameter fitted.

### 10.8 Why the one-step law holds (derivation from Boutillier–de Tilière)
1. **Every periodic model is a Fock model.** BdT Prop. 11 (arXiv 2405.20284): any positive weights on the Aztec diamond are gauge
   equivalent to Fock weights K_{w,b} = E(α,β)/(θ(t+d(f))θ(t+d(f'))) on the spectral curve, with train-track angles α_j, β_j, γ_j, δ_j
   (points of A_0) and the real point t of the Jacobian. For k×ℓ-periodic weights the angles are periodic (α, β period ℓ; γ, δ period k
   in their indexing) and t, d are the Kenyon–Okounkov data (BCdT23 Rem. 50; BN §2.3 "t + d(v) = Δ − u(D_v)").
2. **The shift is the theta argument of K⁻¹.** BdT Thm 13: K⁻¹_{b,w} = (2πi)⁻² θ(p)⁻¹ ∬ θ(p + v − u) E(u,v)⁻¹ g_{b,0}(u) g_{0,w}(v) Π_j[…] + (local term),
   with p = Σ_{j=1}^n (δ_j − β_j) − t − d(0) for the diamond A_n whose corner face is 0. BN derive Theorem 1.2 from exactly this structure
   (their (65)–(69): the only N-dependence of the leading kernel is through θ(·− e^{(kN)}) and the normalising θ(e^{(kN)})), so the
   discrete-Gaussian shift is e(n) = −p(n) up to an n-independent constant (and the sign/basis conventions fixed in §10.4).
3. **One size step = one angle pair.** With the corner fixed, p(n+1) − p(n) = δ_{n+1} − β_{n+1} (as points of Pic⁰, i.e. u(δ_{n+1}) − u(β_{n+1})).
   Hence e(n+1) − e(n) = u(β_{n+1}) − u(δ_{n+1}): one point from each of two train-track families, indices advancing by one per size, so
   with periods ℓ and k. The sum over kℓ consecutive sizes is k Σ_i u(β_i) − ℓ Σ_j u(δ_j), which is BN's (19)–(20) velocity.
4. **Identification with points at infinity.** A Fock angle is the point of A_0 where the corresponding zig-zag's monodromy is realised:
   the (β,−1) strands of bn_K (monodromy Π_jβ_{j,i}) are the q∞,i, the (−1,γ) strands (Π_iγ_{j,i}) are the p0,j (§10.6). This gives
   e(n+1) − e(n) = u(q∞,1+(n mod ℓ)) − u(p0,1+(n mod k)), the law verified numerically in §10.6–10.7.
Status: steps 1–3 are BdT/BN results read at the level of the theta argument; step 2's identification "shift = −p + const" is stated in
BN only for sizes kℓN, and here it is used for every n (the BdT formula holds for every n, so nothing new is needed beyond tracking
conventions). Step 4's angle ↔ strand matching is standard (Fock 2015; BCdT23) but its orientation/sign conventions were fixed numerically.
Not a written proof; a referee would ask for the convention bookkeeping of steps 2 and 4 in full.

## 11. Hexagon (lozenge tilings, 3-periodic weights) — first results
* Engine (hexagon/hex_lgv.py): Lindström–Gessel–Viennot with ball arithmetic (python-flint arb, 1–6k bits), a paths
  (0,i) → (b+c, c+i), steps H, D with weights wh[x%3][y%3], wd[x%3][y%3]; mean of any linear height functional as
  d/dλ log det M = tr(M⁻¹M'). Validated by brute force at a=b=c=3 (5e-16) and column sums = a exactly. N=60 in ~1 s.
* Weights hexw2 (σ=0.45, seed 3), a=b=c=60: one flat region, a central gas bubble (exact integer slopes (−1,2) per period,
  17 grid blocks, map60.log), facet offset 0.50731. No other gas region on the grid (genus-1 curve; consistent with the
  unramified double-cover case of Bobenko–Bobenko §7.2, one central bubble).
* The facet mean does NOT drift: equal sides N = 36..117 step 3 (weights hexw) and single-side sweeps a = 45..69 step 3 (hexw2)
  give exactly two values, alternating with the parity of (side/3) — offsets 0.2410 / 0.1740 (hexw2), 0.2685 / 0.8369 (hexw),
  0.4947 / 0.5475 (hexw3, still converging). Once a side differs from the others by more than ~10 %, the window leaves the bubble
  (non-integer slopes), so larger asymmetries are untested.
* Tentative reading: per period of any side the discrete shift moves by a half-period (or the scale is so concentrated that the
  mean only sees a 2-torsion change). Plausible mechanism: on the double cover R̂ the relevant differential dζ3 is π-antisymmetric
  (residues ±1 on α±, β±, γ±; BB24 Table 3), which would force a 2-torsion velocity. Not yet tested against R̂'s period matrix.
* **The discrete component is there** (hexagon/hex_cf.py: exact pmf of the 3×3-block height sum S from the characteristic
  function det M(θ)/det M(0) in complex ball arithmetic, 54-point DFT; clusters.py). S shows a main cluster plus satellites
  displaced by exactly 9 (= one unit of facet height on all 9 faces). Cluster masses (weights hexw2):
    state A: P(−1)=6.4e-3, P(0)=0.9915, P(+1)=2.0e-3   → e ≈ −0.05
    state B: P(−1)=4.4e-3, P(0)=0.929,  P(+1)=6.6e-2   → e ≈ +0.17
  (crude two-cluster estimates; the implied q is 1.8 vs 1.3, so the e values carry maybe ±0.05).
* **The state depends only on the parity of (a+b+c)/3**, symmetric in the three sides: A for (48,48,48), (54,54,54), (54,48,48);
  B for (51,51,51), (57,57,57), (51,48,48), (48,51,48), (48,48,51). Each one-period step of ANY side toggles A↔B.
* So the earlier "half-period velocity" reading is wrong: a linear flow with 2v ≡ 0 would give e_B = e_A + ½, predicting
  P(+1)/P(0) ≈ 0.5, against 0.07 measured. The data instead fit an affine involution e ↦ c − e per side-period (c ≈ 0.12).
  A natural source: the covering involution π of the double cover R̂ acts as −1 on the anti-invariant part of Jac(R̂).
  Open: compute R̂'s period matrix and the predicted c; get a clean deconvolution of the local and discrete parts.
* **Cleaner windows (hexdist6/9.py: 6×6 and 9×9 blocks, 108- and 243-point DFTs).** The large satellite is window-independent
  (state A: P(−1)/P(0) = 1.92e-3 → 1.81e-3; state B: P(+1)/P(0) = 0.0698 → 0.0696), while the small one keeps shrinking
  (2e-3 → 1.5e-4 → 2e-5): it was local-fluctuation contamination, so the three-cluster q estimates above are biased and are withdrawn.
* **Spectral curve** of the lozenge model (hexcurve.py: honeycomb Kasteleyn on the 3×3 torus, w_{x,y} → b_{x,y} [1],
  b_{x+1,y} [wh], b_{x+1,y+1} [wv]): genus 1, Im B = 0.69950. For the unramified double cover R̂ → R with X̂1 covering X1 twice,
  the normalised period is B̂ = B/2, so the predicted discrete-Gaussian scale is q = 1/Im B̂ = 2/Im B = 2.8592.
* **With q = 2.8592 fixed (no fit)**, the two robust satellite ratios give e_A = −0.14862, e_B = 0.35168:
  **e_B − e_A = 0.50030**. The withdrawn "involution" reading is replaced by: per period of any side the shift moves by a half-period,
  e(a,b,c) = e_0 + ½·(a+b+c)/3 (mod 1), with scale −1/B̂. The predicted small satellites (8.7e-6 and 2.5e-7 of P(0)) are below
  the shrinking measured values, as they should be.
* **Second weight set (hexw, σ = 0.8, seed 5), blind with the same rule.** Im B = 0.52317 → q = 2/Im B = 3.8228.
  9×9 window, N = 54 and 57: state A P(−1), P(0), P(+1) = 4.7e-6, 0.99999, 8.1e-6; state B 0.4316, 0.5684, 1e-7.
  With q fixed: e_A = 0.01199 (both small satellites then predicted at 4.6e-6 and 8e-6 — matching), e_B = −0.48854.
  **e_B − e_A = −0.50053 ≡ ½ (mod 1).** Two weight sets, very different e and q, same half-period step.
* **e₀ from spectral data: first attempt, no match.** hex_abs.py computes, for each weight set, the tentacle Abel images L, the KO
  divisor of w_00 (one point on the oval) and its absolute Re u from the diagonal tentacle with largest |zw| (cross-checked against L
  to 1e-4). Ansatz (Aztec-style, halved for the double cover): ê_A = s·(Δ − u(D) + u(X) − u(Y))/2 + h/2, Δ ∈ {0,½}, s = ±1,
  h ∈ {0,1}, X, Y any tentacles (728 hypotheses), required to hit both sets' e_A (−0.14862, 0.01199): best max error 0.0099,
  i.e. chance level. The halving û = u/2 (mod ½) and the hexagon's six angle families α±, β±, γ± on R̂ (Bobenko–Bobenko §7)
  are probably where the ansatz is wrong; a hexagon inverse-Kasteleyn formula with an explicit theta argument would settle it.

### 10.9 The (100) coefficients read directly off refined partition functions
code/f1cf.c, f1cf2.c: exact complex characteristic function E[exp(2πi t·Ỹ)] of the two facet-window heights (Ỹ in lattice
units, 48×48 windows, BN-aligned genus-2 model, size 192), by urban renewal with complex tilted weights; t on a 2D grid |t| < 3,
Gaussian taper; the density is integrated over lattice cells to give Z_{N,m}/Z_N = P(facet heights = m) (f1_refined2.py; cells sum
to 1.001). Comparison with the discrete Gaussian with theory scale Q = (Im B)⁻¹ and the FIT-FREE shift e(192) = (0.7662, 0.1486):
  m = (0,0): 0.8542 vs 0.8478;  (−1,0): 0.0973 vs 0.0985;  (0,1): 0.0499 vs 0.0503;  (−1,−1): 1.31e-3 vs 1.34e-3
  (smallest cells 4–7e-4 are within leakage). Max log-ratio error on the three large cells: 0.012.
So in (100)'s language: log Z_{N,m} − log Z_{N,0} = ½ mᵀF₂″m + F₁′·m with F₂″ = −2π(Im B)⁻¹ and F₁′ = 2π(Im B)⁻¹e — the
first variation of the N¹ term is the BN shift, with the constant e computed from KO spectral data. This is the literal form of the
§4.5 check, done on refined partition functions rather than on the mean.
* **Unit (non-period) side steps** (du_*.log, 3×3 window, hexw2): (49,48,48) and (48,49,48) stay in state A (P(+1) ≈ 2e-3);
  (50,48,48) A-like (5e-3); (48,48,50) is a third state (P(−1) = 0.44). So the half-period law holds per full period only;
  single unit steps move e by side- and residue-dependent amounts (as in the Aztec one-step law, where single steps are
  differences of angles from two different families). This rules out "each new track adds the covering half-period η".

## 12. Literature found (Dec 2026) and how it closes the general-domain question
* **Berggren–Borodin–George, "Tau functions in the dimer model", arXiv 2612.18992 (11 Dec 2026).** For a periodic bipartite dimer
  model and boundary data c ∈ Z^{E(N)} (one integer per zig-zag class), the AZ-graph partition function equals a τ-function = a theta
  function on Jac(Σ) at the point given by the line bundle L_c ≅ O_Σ(S_w + d(w) − Σ_e c_e ν_e), ν_e the point at infinity of side e
  (their Lemma 4.3, §5.2). For the Aztec diamond c = (n, −n, 0, 0) in the order (w=0, z=∞, w=∞, z=0), so one size step changes the
  theta argument by μ(ν_{w=0}) − μ(ν_{z=∞}) — with k- and ℓ-fold sides, one point from the w=0 side and one from the z=∞ side,
  cycling. **That is exactly our one-step law e(n+1) − e(n) = u(q∞,·) − u(p0,·) (§10.6–10.8), found independently from BdT.**
* **General conjecture (stated for AZ domains, i.e. domains bounded by zig-zag segments, any periodic bipartite graph):** the facet
  heights carry a discrete Gaussian with scale −B⁻¹ and shift equal to the τ-function's theta argument
      e(c) = Δ − μ(S_w) − μ(d(w)) + Σ_e c_e μ(ν_e),
  i.e. each unit of boundary on side e moves the shift by μ(ν_e). BBG prove the partition-function identity; the identification of the
  discrete-Gaussian shift with this argument is the conjecture. Numerical support: both genus-2 Aztec models at every size (§10.4–10.7),
  the refined partition functions (§10.9), and the translation law (§10.1, moving d(w)).
* **Hexagon: van Horssen–Kuijlaars, arXiv 2611.24278 (18 Nov 2026)** treat exactly our case (3×3-periodic lozenge hexagon, genus-1 curve,
  smooth phase with six cusps), proving limit shape and local limits on the unramified genus-1 double cover R̂ cut along the support of an
  equilibrium measure; their Fig. 5 shows R̂ with periods (2, τ), i.e. B̂ = B/2 — the scale we measured (q = 2/Im B, two weight sets).
  They list GFF and "possibly a discrete component as in [BN]" as future work. The regular lozenge hexagon is not an AZ domain for the
  triangle Newton polygon, which is why the Aztec-style ansatz failed: e₀ for the hexagon needs the τ-function on R̂, not on Σ.

## 12.1 Hexagon unit-step law (hexw2, 9x9 windows, base 54^3, exact pmfs)
e(54,54,54) = -0.1486. Unit steps per residue (first, second, third step of each side):
  a: +0.1101, +0.2294, +0.1605   (sum +0.5000)
  b: +0.1867, +0.0892, +0.2241   (sum +0.5000)
  c: -0.1570, -0.1818, -0.1612   (sum -0.5000)
Each side's three steps sum to exactly a half-period (to 1e-4), confirming §11 step by step. The individual steps are NOT constant,
so the shift is not linear in side length within a period; it moves by residue-dependent amounts, as in the Aztec one-step law.
Attempt to identify steps as halved Abel differences (L_j - L_i)/2 (+h/2) of the 9 boundary points: every step has a match at 1e-3,
but with 144 candidates per step that is chance level. Suggestive: side a's three best matches close a cycle on points {6,4,0}
and side c's on {1,4,7}; side b's do not. Not claimed.

## 12.2 Blind test of the fitted step rule on the second weight set (hexw) — failed / inconclusive
Constrained rule family (each side's step r = ±(L_F(r) − L_G(r))/2, two boundary families indexed cyclically): 432 rules per side.
Best rules on hexw2 (rms 0.0012/0.0020/0.0018) all use families B, C. Pre-registered (prereg_hexw.json) and run on hexw, 54^3 base:
  a: measured +0.110, +0.202  vs predicted +0.083, +0.319
  b: measured +0.202, +0.123  vs predicted +0.228, +0.058
  c: measured −0.071, −0.174  vs predicted −0.174, −0.228
Prediction fails. Caveat: on hexw the base shift is near an integer, so most satellites have mass 1e-5–1e-4, the same size as the
local-fluctuation contamination seen in §11; only (54,56,54), (56,54,54), (54,54,56) have satellites above 1e-3, so the hexw steps
themselves are uncertain at the ~0.05 level. Either way, fitting Abel pairings is not a route: the hexw2 fits were look-elsewhere.

## 12.3 Zig-zag labels, and a confound in the hexagon step data
* Tentacles labelled by zig-zag identity (side n=(0,-1): rows y, root 1/Π_x wh[x][y]; side n=(1,0): columns x, root
  Π_y wh[x][y]/Π_y wv[x][y]; side n=(-1,1)/√2: diagonals x−y≡k, root Π wv). The sorted-τ order permutes differently on the two
  weight sets, which invalidated the §12.2 transfer test. Redone in label space (labelrule.py):
  - side b: rule (X_r − K_{r+1})/2 fit on hexw2 (rms 0.0020) predicts hexw blind to 0.0003;
  - side a: best hexw2 rules fail on hexw (0.08 / 0.02), and the hexw a-steps are confirmed from a second base with large satellites
    (0.1104, 0.2024 vs 0.1099, 0.2023), so this is a real failure;
  - side c: steps on hexw depend on b (b=54: −0.071, −0.174; b=56: −0.215, −0.070).
* Diagnosis: hexdist9 centres the window at ((b+c)//2−3, (a+c)//2−3), so a unit step also moves the window by 0 or 1 lattice step
  depending on parity. The measured steps therefore mix the boundary law with the face-translation law (§10.1), which is why c-steps
  depend on b. The side-b success is the one side whose steps move only X0, and may be partly luck.
* Next: redo the unit steps with the window fixed relative to one corner (as in the Aztec aligned runs, §10.6), so a step changes
  only the boundary. Then the label-space test is clean.

## 12.4 Window pinned at (51,51): the drift was NOT the confound (retracts the §12.3 diagnosis)
Fixed-window steps (hexdist9f.py, f_*.log) agree with the moving-window steps to 1e-4 on both weight sets:
  hexw2  a +0.1101 +0.2294 | b +0.1868 +0.0891 | c −0.1569 −0.1818
  hexw   a +0.1099 +0.2023 | b +0.2020 +0.1230 | c −0.0714 −0.1744
So moving the window by one lattice site inside the bubble does not change e at this accuracy, and the b-dependence of the c-steps
(§12.3) is real: a step on one side depends on the residues of the other sides (the corner positions), not only its own.
Label-space test with fixed windows: side b's rule still transfers blind (0.0004); side a's does not (best transfer 0.08), with
satellites ≥1e-4 on both sets. The rule class "own-residue cycling half-Abel difference" is falsified for side a.
Curiosity, not claimed: the first a-step is +0.1101 / +0.1099 on two unrelated weight sets.

## 12.5 Two more hypotheses killed
* Single-family rule (each step on a side = ±½ L of one zig-zag of a single family, the one "parallel" to the side, plus a constant):
  best rms 0.025–0.044 across both weight sets for every side. Dead.
* Weight-independence of the first a-step (+0.1101 / +0.1099 on hexw2 / hexw): third weight set hexw3 (Im B = 0.8411) gives
  +0.186 (fixed window, e 54^3 = −0.2333, satellites ~1e-3). Coincidence. Dead.

## 12.6 Bobenko–Bobenko (arXiv 2407.19462 §7) and the widest two-point test
* BB §7.2: on the hexagon the weights come from Σ but everything lives on the double cover R̂; each train-track label α lifts to
  α^−, α^+ = π(α^−) (π the deck involution), with cyclic order α^− < β^− < γ^− < α^+ < β^+ < γ^+ on the real oval — i.e. the two
  ends of a lozenge track on OPPOSITE sides of the hexagon sit on opposite lifts. In the unramified case π is translation by the
  2-torsion point η of the elliptic curve R̂.
* Derivation of the half-period law (§11) from this: one full period of a side adds three tracks, labels r = 0,1,2 of one family.
  Each new track contributes A(α_r^+) − A(α_r^−) = η to the boundary divisor, so the period contributes 3η = η = ½ (mod periods),
  the same for every side and every weight set, as measured. Individual steps are η plus corner terms (corners move when a side
  grows) that cancel over a period; this is why per-step values are not a function of the step's own label.
* Widest two-point class (any two families incl. equal, any permutations, sign, per-step sheet h_r; 612 rules/side), fit on hexw2,
  tested blind on hexw: a: 12 rules fit (<0.003), none transfer (<0.005); b: 2 fit, both transfer (0.0003; one rule up to symmetry);
  c: 14 fit, none transfer (hexw c satellites ≥2.5e-5, less reliable). The a- and c-steps are not two-point half-Abel differences:
  the corner terms involve more points. Not fit further — that would need more data per side than six exact runs give.

## 12.7 The naive double-cover boundary divisor is too coarse (constraint, not a result)
If the BBG boundary divisor carried over to R̂ with each lozenge track t contributing A(α_t^+) − A(α_t^−) and nothing else, then
because π is translation by η the divisor would be (#tracks)·η = (a+b+c)·η: every unit step would be exactly ½. Measured unit steps
are 0.09–0.23, summing to ½ per period. So on the hexagon something beyond the track endpoints enters the shift — the corner
contributions (or an S_w / base-point term that moves with the corners). With the window fixed relative to the origin corner and new
tracks added away from it, the discrete Abel image of the window does not change, so it is not d(w) either. This rules out the
direct transplant of BBG to R̂; the hexagon needs its own τ-function computation.

## 12.8 Coupling structure of the unit steps (hexw2, fixed window (51,51), exact)
New runs: (55,54,55), (56,54,55), (55,55,54), (54,55,55).
  a-steps:  at c=54: +0.1101, +0.2294      at c=55: +0.1608, +0.1829     -> a couples to c
  b-step 1: at a=54: +0.1868               at a=55: +0.1865              -> b does NOT couple to a
  b-step 1: at c=54: +0.1868               at c=55: +0.1102              -> b couples to c
  c-step 1: at a=54: −0.1569               at a=55: −0.1063              -> c couples to a (and to b, §12.3)
  (earlier, hexw: a-steps at b=54 and b=56 agree to 5e-4 -> a does not couple to b)
So in path coordinates (paths (0,i)->(b+c,c+i), window fixed relative to the corner (0,0) where sides a and b meet), a and b
decouple and c couples to both. Reading: changing a or b moves only boundary adjacent to the origin corner, while changing c
translates the far part of the boundary by (1,1) relative to the window, which brings in a window-relative Abel term (§10.1-type)
that depends on the other sides' residues. A symmetric formulation should put the window at a fixed position relative to the
hexagon's centre rather than a corner; then all three sides should behave alike.
Exact coincidence: the full pmfs of (56,54,55) and (54,55,54) agree to 2e-8 (e = 0.03813 both). Since the window pmf is
local part × discrete Gaussian, equal pmfs means equal shift; a nontrivial relation the eventual law must satisfy.
Shift-relabelling of a-steps by c (r -> r+2) fits the first a-step at c=55 (0.1605 vs 0.1608) but not the second. Not claimed.

## 12.9 Correction to §12.8, and separability
* The §12.8 "window-relative Abel term" explanation is inconsistent with §12.4: there the window moved by one lattice step
  (Y0 51 -> 52 at a = 56) and e did not change (1e-4). So e at fixed window is a function of the boundary alone, and recentring the
  window would not change the step data. The planned centre-relative rerun was not done for that reason.
* Separability (hexw2, exact): e(a+1,b+1,c) − e = Δ_a + Δ_b to 3e-4, but the a–c and b–c mixed differences are 0.051 and −0.077.
  So e(a,b,c) = f(a,c) + g(b,c) on the tested range, with genuine a–c and b–c interaction.
* Track-label argument: with paths (0,i)->(b+c,c+i), the new path added when a grows is one track; its two ends carry the same label
  on opposite lifts, so the endpoint divisor changes by η (constant ½), and the other tracks keep their labels and sides. Any formula
  built only from boundary-track endpoints on R̂ therefore predicts constant steps of ½ — contradicted by the data. The missing term
  depends jointly on (a, c) and (b, c) residues, i.e. on the corners (0,a)–(c,a+c) and (b,0)–(b+c,c) that bound side c.

## 12.10 The corner term is arithmetic (periodic in residues), with a small smooth remainder
hexw2, fixed window: e(54,54,57) − e(54,54,54) = −0.4997 (half-period, as §11). a-step at c=57: +0.1120 vs +0.1101 at c=54
(same residue). So the a–c interaction is a function of residues to within 0.002; the 0.002 residual is the size expected of a
smooth shape-dependent (1/N) correction. e(a,b,c) = (half-period count) + f(a mod 3, c mod 3) + g(b mod 3, c mod 3) + O(1/N).

## 12.11 Full residue tables (hexw2): the b-side law is found; the a-side is not a two-point law
Steps (fixed window, exact; third entry of each period from the exact half-period sum):
  f (a-step) [a mod 3][c mod 3]:  c≡0: .1101 .2294 .1605 | c≡1: .1608 .1829 .1563 | c≡2: .1141 .1778 .2080
  g (b-step) [b mod 3][c mod 3]:  c≡0: .1868 .0891 .2241 | c≡1: .1102 .1569 .2329 | c≡2: .1781 .1645 .1574
Search: step = ±½(L_F[u·i+v·j+o] − L_G[u'·i+v'·j+o']) (+0, ½), all family pairs and all linear index forms (~26k rules), 9 entries.
* **b-side law:** g(b,c) = ½ ( A(X_{b+c}) − A(K_{b+1}) ), rms 0.0015 over all 9 entries (next best rule 0.0059). Here X_i is the
  column zig-zag x≡i and K_k the diagonal zig-zag x−y≡k (labels as in §12.3). At c≡0 it is the §12.3 rule, which transferred
  blind to hexw at 3e-4. Nine numbers at 1.5e-3 from a fixed two-point rule is far beyond chance for 26k rules.
* **a-side:** best two-point rule rms 0.0114 — no two-point law. Open.

## 12.12 Deconvolution, exact b-side law, blind confirmation
* Estimator fix. Single-satellite estimates disagree by up to 0.01 when e≈0 (local tails contaminate the small satellite). Since the
  window pmf depends only on e (§12.8 coincidence), every run is p_r = κ ⊛ Σ_j M_j(e_r) δ_{81j} with ONE local kernel κ (same weights,
  same window). deconv.py fits κ and all M_r jointly (alternating LS in Fourier), fixes the Z3 gauge with one reference shift, and fits
  e_r from M_r with the discrete Gaussian of scale q = 2/Im B. Residuals: 1e-8–1e-6 for all 18 hexw2 runs and all 9 hexw runs. This
  also confirms the scale 2/Im B to that accuracy. All e values below are deconvolved.
* Clean tables (hexw2):  a-step [a][c]: c0 .1120 .2271 .1609 | c1 .1611 .1801 .1588 | c2 .1141 .1780 .2079
                         b-step [b][c]: c0 .1840 .0911 .2249 | c1 .1103 .1589 .2308 | c2 .1781 .1648 .1571
  c=57 reproduces c=54 exactly (a-step .1120): the corner term is exactly periodic; the 0.002 "smooth part" of §12.10 was estimator error.
* **b-side law (exact):**  e(a,b+1,c) − e(a,b,c) = ½ [ A(X_{b+c}) − A(K_{b+1}) ]   (A = real Abel image of the zig-zag's point at
  infinity, X_x columns, K_k diagonals x−y≡k, labels §12.3). Fit on hexw2: all 9 entries, rms < 1e-5. **Blind on hexw (different
  weights, Im B 0.523 vs 0.700): 4 entries, errors 1.5e-6, 1.4e-6, 1.8e-7, 6.9e-7.**
  Summed: g(b,c) = ½ ( Σ_{x=c}^{b+c−1} A(X_x) − Σ_{k=1}^{b} A(K_k) ): the column tracks crossing the top side [c, b+c) and diagonal
  tracks 1..b — a boundary-divisor law on R̂ with weight ½ per track, as BBG would suggest, but with the tracks counted on specific
  sides.
* a-side: still no law. Exhaustive: 2-point and 4-point half-differences (any families, linear index forms, sign, ½), mixed half/full,
  and "free Y values + one X or K point": best rms 0.008. Exact invariances observed: e(55,54,54)=e(54,56,55), e(55,54,55)=e(54,56,56),
  e(56,54,56)=e(54,55,55), e(56,54,55)=e(54,55,54) (deconvolved, to 1e-5).

## 12.13 a-side law found
Free-value search (row values free, one exact partner point): a-step(a,c) = C − y_{a+c+1} + ½A(K_{−a}) fits all 9 hexw2 entries to
rms 2e-6 with 3 parameters. The free y's are the row zig-zag Abel images, relabelled: y'_r = ½A(Y_{r+2}) with +½ on the label whose
tentacle (index 8) sits at the cut of the cyclic order where the Abel images wrap (L_8 = −0.52 next to L_0 = +0.47); on the double
cover, crossing that cut costs a half-period. Matching error 1.3e-4.
**a-side law:**  e(a+1,b,c) − e(a,b,c) = ½ + ½ [ A(K_{−a}) − A(Y_{a+c}) ]   (+½ if Y_{a+c} is the cut tentacle),
with the constant ½ forced by the half-period sum rule (the other two thirds are off by 1/3). hexw2: rms 6e-5 over 9 entries.
**Blind on hexw: predicted +0.1105, +0.2023; measured +0.11038, +0.20238 (errors 1.2e-4, 1e-4), no free parameters.**
The 1e-4 residual (vs 1e-6 for the b-law) is plausibly the accuracy of the computed Y-tentacle Abel images (two of the three Y roots
are nearly degenerate on both weight sets).
Pair of laws:  b-step = ½[A(X_{b+c}) − A(K_{b+1})],   a-step = ½ + ½[A(K_{−a}) − A(Y_{a+c})].
Each step on a side adds the half-Abel image of one zig-zag of the family transverse to the far side, indexed by the far corner
(x = b+c, resp. y = a+c), minus one diagonal zig-zag indexed by the near corner (k = b+1, resp. −a). Remaining unknowns for the full
e(a,b,c): the pure c-dependence at a≡b≡0 (3 numbers) and e0.

## 12.14 c-side law and the closed form
* c-step at a≡b≡0: ½[A(X_c) − A(Y_c)] (cut rule as §12.13). Joint fit on both weight sets (5 numbers): rms 8.8e-5, unique (next rule
  0.014).
* **Closed form** (a,b,c counted from multiples of 3; Ã = ½A + ½·[cut tentacle]):
    e(a,b,c) = e0 + Σ_{j<c} [Ã(X_j) − Ã(Y_j)] + Σ_{i<a} [½ + Ã(K_{−i}) − Ã(Y_{i+c})] + Σ_{i<b} [Ã(X_{i+c}) − Ã(K_{i+1})]
  closed_form.py: all 18 hexw2 runs, max error 5.3e-5 (rms 3.5e-5); all 9 hexw runs, max 8.0e-5 (rms 5.5e-5); one e0 per weight set
  (hexw2 −0.14838, hexw +0.01142, window (51,51)).
* e0: integer combinations Σ n_i Ã(tentacle_i) (+0, ½), |n_i| ≤ 2, same on both sets: best 1.9e-4 — at chance level for 3.9M
  hypotheses, and 4x the e0 accuracy. Not identified. By analogy with the Aztec absolute formula (§10.5), e0 should be the window's
  face Abel image (Fock discrete Abel map on R̂) plus the Riemann-constant term, neither of which is a tentacle combination.

## 12.15 e0: window-independence, and the searches that failed
* Window translated by a full weight period, (51,51) -> (54,51) and (51,54), at (54,54,54): deconvolved e identical to 1e-8. So e is
  independent of the window (no Fock face term, unlike the Aztec case where the corner-relative face map entered); e0 is a constant of
  the weights alone. Weight-independent family sums: ΣÃ(X) = 1/6, ΣÃ(Y) = ΣÃ(K) = −1/3 on both weight sets.
* Searches for e0 = Σ n_i Ã(tentacle_i) + c_u·u(D_w00) + h, n_i ∈ {−1,0,1}, c_u ∈ {0,±½,±1}, both u(D) base choices,
  h ∈ {0, ±1/6, ±1/3, ½}, same formula on both weight sets: 1.18M hypotheses, ZERO within 6e-4 (chance expectation ~1.7).
  e0 is not built from these ingredients; it needs a term not yet computed (candidates: the Riemann constant of R̂ with the spin
  structure picked by the hexagon, or a Prym-type term of the unramified cover).

## 12.16 e0 depends on the hexagon's position on the weight lattice: corner law (blind-confirmed)
Hexagon (54,54,54) translated by one site relative to the weights (weights rolled, window kept at the same absolute place, so the local
kernel is unchanged; the height functional shifts by a deterministic integer, absorbed by a free roll in deconv_new.py; Fourier
residuals 1e-7–1e-8):
  hexw2: Δx = +0.36794, Δy = +0.22402.
Search among Σn=0 tentacle combinations is at chance level overall, but the two shortest natural hits are full-Abel (2×half) and
mirror the step laws:  Δx = A(X_0) − A(K_1)  (err 1e-5),  Δy = A(K_0) − A(Y_0)  (err 1.4e-4).
**Pre-registered (prereg_shift_hexw.json) and run on hexw: predicted Δx 0.40497, Δy 0.22099; measured 0.40497, 0.22075
(errors <1e-5 and 2.4e-4).** So e0 = ε + (face Abel image of the origin corner relative to the weights), with full-Abel weights;
the window itself does not enter (§12.15).
The remaining constant ε (e0 at the reference placement) is still not a combination of tentacle images and u(D_w00):
n ∈ {−2..2}^9, |n|_1 ≤ 6, c_u ∈ {0,±½,±1}, h ∈ {0,±1/6,±1/3,½}: 3.46M hypotheses, zero within 2.5e-4 on both sets (chance ~0.9).

## 12.17 ε: wider search, still nothing
n ∈ {−2..2}^9 with |n|_1 ≤ 4, c_u ∈ {0,±½,±1,±2}, both base tentacles for u(D_w00), h ∈ {0,±¼,±1/6,±1/3,½}: 595k hypotheses,
zero within 1e-3 on both weight sets (chance ~2.4). Together with §12.15–16: ε is not a Z-combination (or ½Z) of the tentacle images,
u(D_w00), and simple fractions. Next is not more search: ε has to be derived (theta characteristic / Riemann constant of R̂ and the
normalisation of the window height functional), or measured on more weight sets so its dependence on the curve can be fitted.

## 12.18 Unified reading of the step laws (towards the polygon conjecture)
Path coordinates: corners P0=(0,0), P1=(b,0), P2=(b+c,c), P3=(b+c,a+c), P4=(c,a+c), P5=(0,a). Zig-zag through a corner (x,y):
column X_x, row Y_y, diagonal K_{x−y}. The three laws, written per corner that moves:
  b → b+1 : P1,P2,P3 move by (1,0):  ½[A(X_{b+c}) − A(K_{b+1})]       (column at P2/P3, diagonal at P1)
  a → a+1 : P3,P4,P5 move by (0,1):  ½ + ½[A(K_{−a}) − A(Y_{a+c})]    (diagonal at P5, row at P3/P4)
  c → c+1 : P2,P3,P4 move by (1,1):  ½[A(X_c) − A(Y_c)]  (a≡b≡0)      (column at P4, row at P2)
  hexagon translated by (1,0) / (0,1) relative to the weights: A(X_0) − A(K_1) / A(K_0) − A(Y_0) (full weight).
Pattern: when a side moves outward by one lattice step, the shift changes by half the Abel difference between the zig-zag newly
crossed at one of its end corners and the zig-zag newly crossed at the other, each of the family transverse to the adjacent side;
translating all six corners gives the full difference. This is the candidate rule for general lozenge polygons; not yet tested on a
non-hexagonal domain. ε (§12.17) remains open.

## 12.19 Corner-potential form, and first non-hexagonal test (fails)
* Rearranged closed form: e = [F_X(x) − F_Y(y)]_{P3} + Σ_{i<a} Ã(K_{−i}) − F_K(b+1) + F_K(1) + a/2 + e0, F_F(n) = Σ_{j<n} Ã(F_j);
  P3 = (b+c, a+c). Only the corners P3, P5 (via x−y = −a) and P1 (x−y = b) enter.
* notch.py: generalised LGV, ends (W, c+j) for j < a−k and (W, c+j+d) for j ≥ a−k. d=0 reproduces the hexagon pmf exactly.
  hexw2, a=b=c=54, k=27, d=1: deconvolved e = −0.33473, so Δ = −0.18639 relative to the hexagon.
  Corner-potential predictions: concave notch corner at (W, ·) gives Δ = 0; at (W−d, ·) gives Ã(X_2) = +0.0762. Both fail.
  No Σn=0 two-point combination within 2.4e-3. The naive "convex/concave corner potential" extension is wrong; the correct notch
  geometry/corner types need working out before more runs.

## 12.20 Notch geometry worked out; corner rule still fails
Region of notch(a,b,c,k,d): lower block = hexagon(a−k,b,c), upper block = hexagon(k,b−d,c+d) on top. The right side acquires a
triangular notch with corners Q1=(W, c+a−k) [vertical→horizontal, same type as P3, convex], Q2=(W−d, c+a−k) [horizontal→diagonal,
P1-type with reversed orientation, concave], Q3=(W, c+a−k+d) [diagonal→vertical, P2-type, does not enter]; P3 moves to (W, a+c+d).
Corner rule with d=0 normalisation: Δ = −[F_Y(a+c+d) − F_Y(a+c)] + [F_K(n−d) − F_K(n)], n = W−c−a+k+1.
For d=1: −Ã(Y_0) + (−Ã(K_0))·(−1) = −0.0905 (other sign of the K term: −0.3879). Measured −0.18639. Fails.
So either the corner potentials of §12.19 are not local (the hexagon decomposition into P1/P3/P5 terms is one of several that agree
on hexagons), or the notch brings in a term absent from hexagons. Distinguishing these needs a family of notch runs (k, d varied)
rather than single predictions.

## 12.21 Notch family (hexw2, a=b=c=54): a smooth, non-Abel term appears
Deconvolved e (mod 1), hexagon base −0.14834:
  k=27: d=1 −0.33473, d=2 −0.49699, d=3 −0.71751   -> d-steps −0.18639, −0.16226, −0.22052; sum over a period −0.56917 (NOT ±½)
  d=1: k=27 −0.33473, k=28 −0.34350, k=29 −0.34879, k=30 −0.36047  -> drifts by ~0.009 per unit k; k=30 vs k=27 differ by −0.026,
  so the dependence on the notch position is NOT periodic mod 3.
Interpretation: for the hexagon, the per-period change of every side was exactly ½ (a lattice/Abel quantity). For the notch, moving
the notch along the side or deepening it changes e by an amount with a smooth (non-periodic) part — the analogue of the Aztec
velocity term 16V (§10.5), i.e. a limit-shape quantity (BN's F1' / first variation of the free energy). On the regular hexagon this
term happens to be rational (1/6 per unit step); for general polygons it is a genuine continuous function of the shape.
Consequence for the polygon conjecture: shift = (smooth term from the limit shape: derivative of the N-order free energy F1 along the
deformation, as in Professor Nicoletti's first-variation suggestion) + (Abel corner terms). The pure corner rule of §12.18–20 cannot
work; testing the full form needs the limit shape (complex height) of the notched domain.

## 12.22 Linearity test of the smooth term (pre-stated)
Prediction if the k-dependence is a smooth term linear in the notch depth d: e(k=30,d) − e(k=27,d) = d × (−0.02574).
  d=1: −0.02574 (input)      d=2: measured −0.04989 vs predicted −0.0515      d=3: measured −0.07486 vs −0.0772
Increments in d: −0.0257, −0.0242, −0.0250. Linear to ~6% with a small curvature, as expected for a smooth function of (d/N, k/N)
at N = 54; a periodic (Abel) term would make the k=30 and k=27 shifts equal at every d. Supports §12.21: the notch shift = smooth
limit-shape term (first variation of F1) + Abel corner terms.

## 12.23 Where the smooth term must come from (reasoning, no new runs)
> **UPDATE (22 Dec 2026): for notches of fixed depth this is now tested without a limit-shape solver, see §12.43. The claim below that it cannot be tested holds only for macroscopic notches.**
For zig-zag-bounded (AZ) domains the "smooth" velocity term is itself an Abel combination: in the Aztec diamond 16V is the period
average of the one-step law, i.e. a sum of tentacle images. A notch with a concave corner is different: in the Kenyon–Okounkov /
Bobenko–Bobenko picture a concave boundary corner maps to a point on the real oval X0 of R̂ whose location is fixed by the limit
shape and moves continuously with (k/N, d/N). The natural form is therefore Δe = ½[A(P_notch) − A(ν)] with P_notch a non-tentacle
point on X0. That explains both observations (non-periodic in k, linear in d to leading order), but it cannot be tested without the
KO map of the notched domain, because Abel images of oval points cover every real value. Next step requires a limit-shape/KO-map
solver for non-convex lozenge polygons (Bobenko–Bobenko §7 generalised); no further exact runs will discriminate.

## 12.24 ε: the "doubled fundamental domain" idea does not give R̂
Idea: realise R̂ as the spectral curve of the same weights on a 3×6 or 6×3 fundamental domain and use its Kasteleyn divisor D̂.
This fails: the doubled-domain polynomial is P_2(z, w²) = P(z,w)P(z,−w), whose zero set is the image of Σ under (z,w) -> (z,w²),
i.e. a curve isomorphic to Σ, not a double cover of it. R̂ is the unramified cover attached to the 2-torsion point η_A (A-period
doubled); it is not the spectral curve of any enlarged periodic graph with the same weights. So û(D̂) has no Kasteleyn shortcut;
ε needs the hexagon's τ-function / theta characteristic on R̂ derived directly.

## 12.25 What BBG actually gives for ε, and why it is still not closed
From 2612.18992 §4–5: L ≅ O_Σ(S_w + d(w) − Σ c_e ν_e) with S_w a *standard divisor* (one point on each compact oval) and the
theta argument ξ = Δ − μ(S) − ...; for the square lattice the regions cut out by the zig-zag lines β_e are Aztec diamonds. For the
triangle Newton polygon of the honeycomb the BBG regions are triangles, not hexagons: the lozenge hexagon is not an AZ graph of Σ.
Its six sides correspond to the six lifted clusters α^±, β^±, γ^± on R̂ (Bobenko–Bobenko §7), i.e. the hexagon is the AZ domain of a
hexagonal "Newton polygon" living on R̂. If BBG transplant to R̂, ε = Re[Δ̂ − μ̂(Ŝ)] + tentacle terms, Ŝ a point on R̂'s compact oval
X̂1 (which double-covers X1). Candidates for Ŝ tested so far: one lift of D_w00 (c_u = ½, h ∈ {0,½}) and both lifts (c_u = 1, h = ½),
with tentacle corrections (vertex changes) — all excluded (§12.15–17). So Ŝ is a point of X̂1 not coming from a Kasteleyn vertex
divisor of Σ; with no Kasteleyn operator on R̂ there is no combinatorial recipe for it. That is the precise open problem.

## 12.26 Kuijlaars' global parametrix and all 18 vertex divisors — ε still not found
* Kuijlaars, arXiv 2412.03115 §8 (special 2-parameter class of this model): the global parametrix is built from theta functions on
  R̂ ≅ C/(2Z+τZ); its divisor is Q*_j on the bounded oval (common zeros of transfer-matrix eigenvector entries; A(Q*_j) = x_j + τ/2),
  theta zeros at 2x_j − 1/6, and the parametrix depends on the parity of N (= number of periods) — the half-period law in his
  language. This identifies the right kind of object for Ŝ: an eigenvector/vertex divisor entering with coefficient 2.
* vdiv.py: Kenyon–Okounkov divisors on the compact oval for all 9 white and 9 black vertices of the 3×3 honeycomb, both weight
  sets, put in the same gauge as u(D_w00). Search ε = c·u(v) + n·Ã + h/12, v over 18 vertices, c ∈ {±½,±1,±2}, n ∈ {−2..2}^9,
  |n|_1 ≤ 4: 6.9M hypotheses, zero within 3e-4 on both sets (chance ~2.5).
* So even with the parametrix's own ingredients ε does not appear as a simple combination. Remaining possibilities: (i) the
  constant needs Kuijlaars' explicit normalisation (prefactors f_j(1/6)=1, the matrix K, the constant ℓ̂ in the g-function), which
  can contribute non-Abel real terms; (ii) his special class is not our weights (our weights are generic, his satisfy (1.4)–(1.6)),
  so a direct comparison needs weights in his class. Next concrete step: build hexw4 inside Kuijlaars' class (α1, α2), where his
  formulas are explicit, measure e0 there, and compare with his parametrix term by term.

## 12.27 Weight set inside Kuijlaars' class (hexw4: α1 = 2, α2 = 0.7, β = 0.3400)
* Tentacles are triply degenerate (each side's three points at infinity merge into P∞, P1, P0); Im B = 0.71761.
* Exact runs + deconvolution (fit residuals ≤ 8e-6): e(54,54,54) = −0.38092; a-steps +0.16667, +0.16666; c-steps −0.16666,
  −0.16667. The step laws predict exactly ±1/6 here (families X, Y, K collapse to points 1/3 apart) — confirmed to 1e-5 on a third,
  structurally different weight set.
* Vertex divisors (vdiv.py) take three values spaced by exactly 1/3 (0.4584, 0.1252, −0.2081), matching Kuijlaars'
  A(Q*_j) = −A(Q*) + j/3.
* e0 = −0.38092 is not yet matched: our Abel map is only good to ~0.015 at degenerate tentacles, and Kuijlaars' explicit Q*
  formula (5.10) does not land on the curve with my identification of his T_j with our (wh, wv) (λ* = −2.857 vs oval roots −3.030,
  −0.700 at z* = 2), so the dictionary between his (z, λ) and our Kasteleyn coordinates needs fixing before his parametrix constant
  can be compared. kq.py computes his Abel map directly on (λ−z−1)^3 = 27(1+β)λz (candidates x(Q*) ∈ {0.0984, 0.3688, 0.5984, 0.8688}).

## 12.28 Dictionary fixed; a candidate ε formula found and then falsified blind
* Our (wh, wv) give exactly Kuijlaars' W(z) and curve. Adjugate zeros of λI − W(z) on the bounded oval: columns (0.35,−0.5),
  (α1,−α2) = (2,−0.7), (1/α2,−α1/α2); rows (2.857,−1.429), (0.5,−0.35), (0.7,−2.0). His (5.10) pairs z* = α1 with λ* = −α1/α2,
  which is off the curve; the column-1 point (α1, −α2) is the consistent reading. Exact Abel images (kq2.py, oval period 1 − 1e-8):
  each triple spaced by exactly 1/3.
* hexw4: e0 = 19/24 − 2x(Q*_col1) fits to 7.6e-5 (≈1700 hypotheses, chance ~0.26). Pre-registered for hexw5 (α1 = 0.6, α2 = 1.8):
  predicted −0.27982; measured e0 = +0.06881 (steps again exactly ±1/6). **Falsified.** A joint search over both class weight
  sets (12 points × c ∈ {±½,±1,±2} × h/24 × lift choices) gives zero formulas within 2e-3.
* Status: ε (e0 at the reference placement) remains unidentified; it is not a simple function of the eigenvector divisor and
  rational constants even inside Kuijlaars' class. Measured values: hexw2 −0.14836, hexw +0.01145, hexw4 −0.38092, hexw5 +0.06881.

## 12.29 ε scan in Kuijlaars' class: e0 = x(Q*) − ½ + O(e^{−π Im τ})
* Size independence: hexw5 at N = 36 gives e0 = 0.06881 (same as N = 54); at N = 27 gives 0.06881 − ½ exactly (half-period law,
  9 periods per side). So scans run at N = 27 (window (24,24)), ~3x faster. Im τ computed directly on (λ−z−1)^3 = 27(1+β)λz
  (kcurve.py; matches the general pipeline to 1e-8).
* e0 (N=54 equivalent) vs x(Q*) = Re A(α1, −α2) (exact, Kuijlaars normalisation A(P1)=½, A(P∞)=1/6):
    (α1,α2)    e0        x(Q*)    Im τ     e0 − x + ½
    (1.5,0.7) −0.40473  0.07174  0.83082  0.02353
    (2.0,0.7) −0.38092  0.08633  0.71761  0.03275
    (3.0,0.7) −0.36426  0.08926  0.59966  0.04648
    (0.6,1.8) +0.06881  0.53574  0.71442  0.03307
    (0.5,0.7) +0.25707  0.73685  0.86182  0.02022   ((1.0,0.7): β = 0.04, bubble too small, discarded)
  e0 tracks x(Q*) − ½ across x ∈ [0.07, 0.74]; the remainder g = e0 − x + ½ is small, positive and ≈ 0.31·e^{−π Im τ}
  (g/e^{−π Im τ} = 0.303–0.320; rms 5e-4 for the one-parameter fit, i.e. not exact). So the leading term of ε is the Abel image
  of the transfer-eigenvector divisor point Q* (shifted by a half-period), and the correction is nome-size: the signature of a
  theta-function ratio or of the equilibrium-measure constant ℓ̂ in Kuijlaars' parametrix. The exact correction is not yet
  identified.

## 12.30 ε found (Kuijlaars class), confirmed blind:  e0 = Re[A(Q*) − 2A(B1)]
> **CORRECTION (22 Dec 2026): the formula simplifies to e0 = −Re A(Q*); the B1 term came from a sign slip, see §12.39.**
The remainder g of §12.29 is exactly A(R1), R1 = (z_max, λ1(z_max)) on the unbounded oval: matches to 1e-5 on the three
best-resolved scan points ((2,0.7), (3,0.7), (0.6,1.8)); 3.5e-4 and 8.4e-4 on the two small-bubble points (β ≈ 0.13–0.16).
Since z − z_max has divisor 2B1 + R1 − 3P∞ and A(P∞) = 1/6, 2A(B1) + A(R1) ≡ ½, so
    e0(54³) = x(Q*) + A(R1) − ½ = Re[ A(Q*) − 2 A(B1) ]   (mod 1),
Q* = (α1, −α2) the adjugate/eigenvector divisor point of λI − W(z), B1 = (z_max, λ_max) the branch point, Abel map normalised
as Kuijlaars (A(P1) = ½, A(P∞) = 1/6, A-period = unbounded oval).
**Blind test** (prereg_e0_4_0.5.json, written before the runs): (α1,α2) = (4, 0.5), β = 2.081, Im τ = 0.497 (outside the fitted
range 0.60–0.86): predicted e(27³) = 0.125351; measured 0.12535 (deconvolution residual 3e-7). Agreement 1e-5.
Status of the hexagon, Kuijlaars class: scale 2/Im B, half-period law, step laws (±1/6), corner law and the absolute constant
are all fit-free. For generic 3×3 weights (hexw, hexw2) the analogue of Q* and B1 still has to be identified (the Abel data there
come from the general pipeline; the same structure — eigenvector-divisor point minus twice a branch point — is the candidate).

## 12.31 Generic weights: transplant of e0 = Re[u(Q*) + u(P1) − 2u(B1)] − ½ not found
Base-free form of §12.30: e0 = Re[u(Q*) + u(P1) − 2u(B1)] − ½. For generic weights: Q* over the 18 vertex divisors (vdiv.py),
P1 over the 9 tentacles, B1 over the 4 extremal points of the compact oval (|z|, |w| max/min; extpts.py), all in one gauge
(oval reference shifted by u(D_w00) − S_w00; tentacles relative to the u(D) base tentacle). Joint search on hexw2 + hexw over
coefficient patterns of total degree 0 and h ∈ Z/12: 77,760 hypotheses, one hit at 5e-4 (pattern −Q + 3T − 2B, chance ~0.3) —
not credible. The general pipeline's Abel data are too coarse at degenerate tentacles to validate on hexw4 (tentacle images that
should coincide spread by 0.03), so the gauge transplant itself is unverified. Open: generic-weight ε. Kuijlaars class: closed.

## 12.32 Exact transfer-curve Abel tool for generic weights; ε transplant still not found
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
* tcurve.py / genE0.py / unb.py: for any 3×3 weights, the curve det(λI − W(z)) = 0 (coefficients fitted exactly), bounded oval
  located between the branch-point pair where the same roots merge, adjugate points Q on it, and the unbounded oval traced arc by
  arc through P∞ (z→±∞), P1 (λ→0) tentacles. Normalisation: bounded-oval period = 1. Reproduces Kuijlaars-class D values exactly.
* Convention calibration without new runs: perturbing hexw4's weights by 1e-3 splits the triple points but moves e0 by ~1e-3.
  The traced oval gives A(P1) − A(P∞) = 0.3333 and A(R1) = 0.0327 (Kuijlaars: 1/3, 0.03275), fixing orientation; the formula
  becomes e0 = −D_gen(Q*_col1) + [u(P1) + ½u(R1) − ½Σu(P∞)] − ½, reproducing −0.38099 (measured −0.38092).
* Generic sets (hexw2, hexw): with any single P1 tentacle and any of the 6 adjugate points: no match (errors ≥ 0.03). Constrained
  search (P1-family coefficients sum 1, P∞-family sum −3/2, Q over 6, 11k rules): best 1.6e-3 on both sets (rule
  c1; (−3/2, 1, −1); (0, −½, 3/2)), at chance level (~0.13) and with unnatural coefficients — not credible.
* Conclusion: in Kuijlaars' class ε is closed (§12.30, blind). For generic weights the split points at infinity enter in a way
  not captured by integer/half-integer tentacle combinations; the τ-function on R̂ for generic weights is needed to say which.

## 12.33 Exact oval tracing; generic ε candidate found and falsified blind
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
* unb.py fixed: a branch point at z = −1.0e-5 (hexw2) / 2.3e-6 (hexw) had been filtered out; with it the unbounded oval threads the
  three z = 0 tentacles through two small loops and the full cycle integrates to 1 − 2e-9 (hexw2), 1 − 7e-9 (hexw). Family sums
  ΣP∞ ≡ ΣP1 ≡ ΣP0 (mod 1) hold, as Abel requires. positions.py gives all 9 tentacles relative to R1.
* Search (degree-0 combinations, Q over 6 adjugate points): e0 = D(Q_r0) + ½[u(P∞,1) + u(P∞,2) − u(P∞,0)] − ½ fits hexw2 and hexw
  to 6e-5 and reduces correctly to the blind-confirmed Kuijlaars value (−0.3809) when the P∞ tentacles merge.
* Blind tests: hexw6 (seed 11, Im τ = 1.31): window not in a clean facet at N = 27 or 54 (deconvolution residual 7e-3–2e-2) —
  void. hexw7 (seed 20, σ = 0.6, Im τ = 0.7435, chosen on curve data only): predicted 0.07872, measured 0.07332 (clean fit, residual
  1e-5). **Falsified** (error 5.4e-3). Generic ε remains open; Kuijlaars-class ε (§12.30) stands.

## 12.34 Generic ε is not Abel-linear in the available data
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
Extended candidate points: adjugate zeros of all three cyclic transfer products W_s = T_s T_{s+1} T_{s+2} (18 points on the bounded
oval, qall.py, refined by 1-D minimisation), coefficients ±½, ±1, ±2; tentacle combinations n ∈ {0,±½,±1,±3/2}^9 with |n|_1 ≤ 3;
offsets in {0, ±1/6, ±1/3, ½}. Requiring hexw2, hexw and hexw7 simultaneously within 4e-4: 47M hypotheses, ZERO hits (chance 0.02).
So for generic 3×3 weights, e0 is not a rational/half-integer combination of Abel images of eigenvector divisors and points at
infinity. In Kuijlaars' class it is (§12.30); generically some non-Abel constant (most likely the equilibrium-measure constant ℓ̂
of the Riemann–Hilbert analysis, which reduces to Abel data only under his symmetries) must enter.

## 12.35 Branch points added: still no Abel formula for generic ε
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
All six z-branch points of the transfer curve located exactly (positions2.py): B1 (z_max), B3 (z_min) on the bounded oval and four on
the unbounded oval; each unbounded one checked by 2A(B_b) + A(R_b) ≡ ΣA(P∞) (holds to 1e-5 on all three sets). Search
e0 = s_Q u(Q) + Σ_b c_b u(B_b) + h, degree 0, Q over 18 adjugate points, c_b ∈ {−2..2}, h ∈ {0, ±¼, ±1/6, ±1/3, ½}, both lifts of
B1: 2.0M hypotheses on hexw2 + hexw + hexw7, zero within 6e-4 (chance 0.003). Together with §12.34 (tentacles, 47M): generic ε is
not a low-integer combination of Abel images of any of the curve's distinguished real points.

## 12.36 Generic parametrix, step 1: the pole data contain no new points
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
Kuijlaars' parametrix rows have poles at zeros of individual eigenvector entries. qentry.py locates the zeros of every adjugate entry
adj_ij(λI − W_s(z)) on the bounded oval (27 entries, brentq): each entry vanishes at exactly two points, the common zero of column j
and the common zero of row i (hexw4 and hexw2; agreement 3e-5, limited by the earlier column/row localisation). So the parametrix
pole data are the 18 points already used in §12.34–35, and the null searches cover them. Consequence: for generic weights the
non-Abel input must come from the other ingredients of the construction — the normalisation values ψ_j(P∞,k) at the three now-
distinct points at infinity (all equal to 1 in Kuijlaars' class, where P∞ is a single triple point) and the location of the cut
(supp μ_eq), which fixes which lift of each point is used. Neither is Abel data of a fixed point; the first is the natural candidate.

## 12.37 Generalising Kuijlaars' Lemma 8.4: divisor count (no closed formula reached)
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
Class case: f_j on R̂ = C/(2Z+τZ), multiplier −1 under u -> u+2; poles at both lifts of Q*_j; zeros at the σ-lift of P∞ (forces
φ_j(P∞)=0) and one free zero Z_j = 2x_j − 1/6 (+τ/2) fixed by Abel. Generic case: φ_j must vanish at the σ-lifts of the THREE points
P∞,k, so f_j needs ≥3 fixed zeros; the only allowed poles are lifts of zeros of the eigenvector entries, i.e. the row-j point
(2 lifts) and the column common zero Q* (2 lifts, cancelled by det E). Degree count: 4 poles, 3 fixed zeros, 1 free zero
  Z_j ≡ 2x(row_j) + 2x(Q*) − Σ_k a_k + const   (a_k = A(P∞,k)),
and the three values ψ_j(P∞,k) are then forced (absorbed by the constant matrix K). This is an Abel-type expression in exactly the
data already searched (§12.34–35), so the generic e0 cannot come from the free zero alone. In the class case e0 = Re[A(Q*) − 2A(B1)]
involves the z_max branch point, which appears in neither the poles nor the zeros of f_j: it must enter through the identification
between the parametrix's theta argument and the DG shift (the z-plane base point/normalisation), and in the generic case that
identification is where the non-Abel piece lives. Closing this needs the full generic RH analysis (steepest descent with a non-
symmetric equilibrium support); not attempted further here.

## 12.38 Moving the base fibre (z_max -> general z): no solution
> **CORRECTION (22 Dec 2026): affected by the branch-sign bug, see §12.39. Conclusions about generic ε below are RETRACTED.**
Generalising the class formula's z_max fibre to the fibre over an arbitrary z in (z_min, z_max): e0(z) = −D(Q*_c1) + u(R_z) + u(P1)
− ½Σu(P∞) − ½ (equals §12.30 at z = z_max). For hexw2, hexw, hexw7 and each of the three λ=0 tentacles as P1: no z in
(z_min, z_max) reproduces the measured e0 (no sign change of the residual). The generic non-Abel piece is not a relocation of the
base fibre along the bounded oval.

## 12.39 Correction: branch-sign bug on the bounded oval
* On the bounded oval u(Q) − u(B1) = −c∫_{z0}^{zmax} dz/P_λ on BOTH branches. genE0.py, qall.py and qentry.py multiplied one branch by
  an extra −1, so divisor points on that branch were misplaced. signfix.py has the correct sign.
* Retracted: every conclusion in §12.32–12.38 about generic ε that rests on those points, including the 47M and 2M null searches, the
  hexw7 "falsified" candidate as a statement about the true points, and the claim that a non-Abel constant is needed.
  Generic ε is OPEN; nothing is currently known to exclude an Abel formula.
* Kuijlaars class: §12.30 used x = x(B1) + D instead of x(B1) − D. With 2A(B1) + A(R1) = ½ the formula becomes e0 = −Re A(Q*).
  Same numbers as before: agrees to 1e-5 at (2,.7), (3,.7), (.6,1.8) and the blind point (4,.5); off by 3.5e-4 at (1.5,.7) and
  8.5e-4 at (.5,.7), the two smallest bubbles (finite size suspected, not confirmed).
* Not affected (do not use this code): scale 2/Im B, half-period law, step laws, corner law.

## 12.40 The two small-bubble mismatches are finite-size effects
Same weights rerun at N = 36 and 54 (three exact runs each; windows (33,33), (51,51)), against e0 = −Re A(Q*), no refitting:
  (α1,α2)    prediction   N=27       N=36       N=54        errors
  (0.5,0.7)  +0.25792     +0.25707   +0.25812   +0.25793    8.5e-4, 2.0e-4, 1e-5
  (1.5,0.7)  −0.40508     −0.40473   −0.40510   −0.40508    3.5e-4, 2e-5, <1e-5
So the formula matches all six measured members of the class to ~1e-5 once N is large enough. (N=27 values shifted by ½.)
Hence size-independence of e0 holds only up to corrections that are visible at N = 27 when the bubble is small.

## 12.41 Non-regular hexagons: law holds where the window is clean; strongly unequal shapes undecided
Prediction = closed form with e0 from (54,54,54) only. The four strong shapes were pre-registered (prereg_nonreg.json, commit 4030464)
with window (54,48); the two mild ones (prediction e0 exactly) were stated before running but not committed.
  weights shape        predicted   measured (mod 1)  error     Fourier residual   main-peak sd (base)
  hexw4  (51,54,57)    −0.38092    −0.38092          <1e-5     4.5e-6             5.3834 (5.3833)   clean PASS
  hexw4  (48,54,60)    −0.38092    −0.38161          7e-4      2.0e-3             5.446             marginal
  hexw4  (45,54,60)    +0.11908    +0.15501          0.036     2.4e-3             5.454             kernel mismatch
  hexw4  (46,53,61)    −0.04759    −0.17197          0.124     7.2e-3             5.595             kernel mismatch
  hexw2  (45,54,60)    +0.35164    +0.36853          0.017     4.0e-2             6.554 (5.447)     kernel mismatch
  hexw2  (46,53,61)    +0.12482    +0.26605          0.141     2.7e-2             6.181             kernel mismatch
The four pre-registered predictions were MISSED. The deconvolution assumes the regular-hexagon local kernel, which these windows do
not have (excess fluctuation), so e is not reliably measured there. Two readings remain: (i) the bubble shrinks as sides become
unequal and the 9x9 window reaches its edge (then errors must fall at larger N, fixed shape); (ii) the cut changes type (ramified, as
van Horssen–Kuijlaars warn) and the law fails. Not decided.

## 12.42 Unequal hexagons: gas centre has a sharp boundary, predicted blind (Kuijlaars class)
* fastpmf.py: det M(θ)/det M(0) = det(I + (W(θ)−W(0))G), G = R M(0)^{-1} L computed once in arb. ~1.7 s instead of ~7 min at N=54;
  equals old runs to 1e-14. CAUTION: double-precision determinants failed for kc_4.0 at N=108, |δ| large (negative variances);
  robust= option (acb, error bounds) fixes it. No negative probabilities in the other stored runs.
* Shape 8:9:10 (hexw4), closed form with no refit: errors −6.9e-4, −8.0e-5, −1.0e-5 at N scale 1, 2, 3. Law holds as N grows.
* Criterion (heuristic, not proved): F(x) = Re∫ω on the bounded oval of C/(2Z+τZ), charges −(a+b)/2, +(b+c)/2, −(a+c)/2 at 1/6, 1/2, 5/6
  (opposite on the other sheet), modes n odd weighted 1/(n sinh(πn Im τ/2)). Centre is gas iff F has 6 real zeros. Derived after
  seeing hexw4; blind for the other two sets (prereg_phase.txt, commit 1722165). Threshold in c for (54,54,54+δ); "seen" = where
  excess local variance switches from falling to rising between N=54 and N=108:
    hexw4   +10.81 / −25.43    seen  +10..+12  / −24..−30   (used to find the criterion)
    kc_4.0  +20.21 / −39.51    seen  +20..+21  / −40..−42   BLIND
    kc_1.5   +7.70 / −19.35    seen   +8..+9   / −20..−22   BLIND
  Three of the four blind brackets sit just outside the predicted value (by under 1 unit in 54), consistent with but not proving a finite-size drift.
* Explains §12.41: (45,54,60) and (46,53,61) are past the boundary for hexw4, so there is no gas bubble at the centre and the
  closed form does not apply. hexw2 (generic) at those shapes is not covered by the criterion.

## 12.43 Smooth notch term identified (Kuijlaars class, regular hexagon, notch depth d = O(1))
Notch: top k of the a = N right-hand endpoints raised by d; η = 1 − k/N. Let s(η) ∈ (1/6, 5/6) be the unique zero, between A(P∞) and
A(P0) on the unbounded oval, of the action differential ω − dlogλ + (η)dlogz at that boundary point (notchpt.py; charges as in vH–K Table 1).
**Conjecture:  Δe = d·[ s(η)/2 − 5/12 ]  mod 1, as N → ∞**   (5/12 = A(P0)/2, so Δe = (d/2)[A(s) − A(P0)]).
* Found on hexw4 N=54 d=1 (19 positions; the constant 5/12 and coefficient ½ read off there). Max deviation 0.0101 (midpoint).
* Convergence at fixed η, N = 54, 108, 162:  hexw4 η=.5: −.0101, −.0043, −.0027;  kc_4.0 η=.5: −.0333, −.0167, −.0099;
  kc_4.0 η=.278: −.0031, −.0017, −.0011. Consistent with O(1/N) or faster.
* BLIND (prereg_notch.json, commit 95466cc), N=108: kc_4.0 d=1, five positions: misses 4e-5, 2e-5, 1.7e-2 (midpoint), 1.7e-3, 3.4e-4;
  kc_4.0 (k30,d2) 5e-4, (k78,d3) 9.6e-3; hexw4 d=2: 9e-4, 1.4e-2 (mid), 1.0e-2; d=3: 1.5e-3, 1.1e-2.
  The other pre-registered entries (30 in all, incl. hexw4 d=1 which were already known) were not run or were not blind.
* This is §12.23's guess with P_notch = s(η) and ν = P0. Not proved. Macroscopic notches (d ~ N) are NOT covered: there the limit shape
  itself changes and s, ω must be recomputed. Generic weights not tested.

## 12.44 Generic step laws re-tested with exact Abel images, all 27 residues
* steplaw.py: tentacles labelled exactly from the transfer curve. X_x: λ=0 at z=−Π_y wh[x]/Π_y wv[x]; Y_y: z=0, λ=Π_x wh[x][y];
  K_k: z=∞, λ/z=Π_x wv[x][x−k]. All nine lie on one interval (R1, R1+1) and the "cut tentacle" rule of §12.13 is not needed.
* Known sets, N=54, 26 steps each: hexw2 max error 1.0e-5, hexw 1.1e-5 (old closed form: 5e-5, 8e-5). The 1e-4 a-side error of §12.13
  was the old Abel pipeline, as suspected.
* BLIND (prereg_steps.json, commit 48b0aea; a, b and c steps, mixed): N=54, 26 steps each:
    hexs102 max 6.3e-5 (window fit 1e-6);  hexs101 max 4.4e-2 (fit 5e-4);  hexw7 max 1.9e-2 (fit 2e-4).
  The two misses shrink at N=108 on 7 test shapes: hexs101 max 1.7e-2 -> 3.0e-3, hexw7 max 1.8e-2 -> 2.1e-3. Consistent with finite
  size, not yet converged. (hexw7 shapes 100: 2.4e-4 -> 1.3e-3 is not monotone.)
* CAUTION: hexw7 values at N=54, including e0 = 0.07332 quoted in §12.33, are therefore NOT converged at the 1e-3 level.
  Any test in §12.33–12.38 that used it to 4e-4–6e-4 had this second problem as well.

## 12.45 Fixed-depth notch on GENERIC 3x3 weights: de = (d/2)[A(s(η)) − A(Y_{a+c})]
> **CORRECTION: valid for d = 1 only; for d > 1 see §12.46.**
* Same as §12.43 with each triple charge split into its three tentacles (exact positions, steplaw.py); s(η) is the unique zero of the
  boundary action differential in (max A(K), min A(Y)). No fitted parameter. Reduces to §12.43 when tentacles merge. gnotch.py.
* hexw2 (not blind): N=54, 15 positions, max |diff| 7.4e-3; N=108, 7 positions, max 2.9e-3.
* BLIND hexs102 (prereg_gnotch.json, commit eef9b2a), all 14 cases run: N=54 max 8.6e-3, N=108 max 4.1e-3.
* Same η, same residue, N=54 -> 108:  hexw2 k/N=1/9: 5.23e-3 -> 2.55e-3; 1/2: −3.56e-3 -> −1.50e-3.
  hexs102 k/N=1/9: −2.3e-4 -> −1.1e-4; 1/2: −1.56e-3 -> −7.7e-4. I.e. errors halve: O(1/N). Linear extrapolation of these four:
  −1e-4, +6e-4, +1e-5, +2e-5.
* Tested only for d=1 on generic weights, right side, regular hexagon. Numerical evidence, not a proof.

## 12.46 Several notches add; corrected depth formula on generic weights
Raise the ends by one unit at heights k_1, ..., k_m (repeats = deeper notch), m fixed, regular hexagon, right side:
    de = ½ Σ_{j=0}^{m−1} [ A(s(1 − k_{j+1}/N)) − A(Y_{a+c+j}) ]   mod 1,   N → ∞.
* CORRECTION to §12.45: the "(d/2)[A(s) − A(Y_{a+c})]" form is wrong for d > 1 on generic weights; each further unit uses the next row
  tentacle. (Same thing for d=1, and in the Kuijlaars class where the three Y coincide, so §12.43 stands.)
* Predictions for both forms committed before running (prereg_twonotch.json, commit d996043): hexw2 and hexs102, 7 configurations each,
  N=54 and 108 (28 runs, all done). Two- and three-notch, depth 2 and depth 3.
    new form: max error N=54 2.6e-2, N=108 1.1e-2.   old form at N=108: 3.9e-2 to 8.5e-2 (ruled out).
  13 of 14 configurations improve from N=54 to 108.
* The exception, hexs102 depth 3 (k=16 -> 32), is a residue change: over N=54,108,162, N·err is constant at fixed k mod 3
  (≈ +0.33, +0.27, +0.91 for k ≡ 0, 1, 2). So the error is c(k mod 3)/N.
* Numerical evidence only; m = O(1), one side.

## 12.47 Notches on both vertical sides add
* Left notch (bottom k starts lowered by one):  de = −½[A(s(1−k/N)) − A(Y_{−1})], sign and reference point read off from the a-step and
  translation laws (§12.13, §12.16); s is the same function as on the right by central symmetry. Adds to the right-side formula §12.46.
* All predictions committed first (prereg_lr.json, commit da52071): hexw2 and hexs102, 7 configurations each (3 left only, 4 both sides),
  N=54, 108; 28 runs, all done. Max error N=54 9.2e-3, N=108 8.4e-3 (hexw2 (56,56)); next largest at N=108 5.6e-3.
* The hexw2 mid/mid case is a residue change, not a failure: N·err for (k,k), N=54,108,162: k≡0: .51 .43 .41; k≡1: .48 .54 .55;
  k≡2: .84 .91 .90. So error ~ c(k mod 3)/N.
* Combined statement (conjecture, m fixed, N -> ∞, regular hexagon with gas centre):
    de = ½ Σ_{right units j} [A(s_j) − A(Y_{a+c+j})] − ½ Σ_{left units i} [A(s_i) − A(Y_{−1−i})].
  Left side tested for one unit only (i = 0). The other four sides (columns, diagonals) are NOT tested.

## 12.48 Single notches on all six sides (exact 120-degree rotation)
* rot.py: relabelling edges (h, v, 1) -> (1, h, v), (X',Y') = (y−x+N, 2N−1−x), wh' = wv/wh, wv' = 1/wh, maps the regular N-hexagon (3|N) to
  itself with rotated weights. EXACT up to gauge: checked in rational arithmetic, Z = (Π wh)·Z(rot) for N=3, 6, once and twice.
  Tentacles rotate as K' = Y − 1, X' = K, Y' = X. So on the next pair of sides the notch reference point is a column tentacle X, and
  on the last pair a diagonal tentacle K, in place of the row tentacle Y; s is the matching zero.
* This is the same conjecture applied to rotated weights, so it tests it on four further weight sets rather than being a new law.
* BLIND (prereg_sixsides.json, commit ae86ebb): hexs102, hexw2, both rotations, 3 right + 3 left one-unit notches each; 48 runs, all done.
  Max error N=54 1.00e-2, N=108 5.8e-3. 22 of 24 cases shrink; not shrinking: [('hexs102r1', 2, -23, -24), ('hexs102r2', 5, -5, -7)] (units 1e-4, N=54 then 108).
  Residue of k changes between sizes in the k=28 and k=41 cases, as in §12.46–47; not separately checked here.
* Not tested: two notches on ADJACENT (non-opposite) sides at once; notches next to a corner; more than one unit on the rotated sides.

## 12.49 Notches on several sides: additive, except that dents close across a corner cancel (crossing rule)
* region.py: exact window pmf for ANY region given as white/black triangle sets. Checks (regchk.py): seven dented N=6 regions, Z > 0 and
  equal in all three rotated frames in exact arithmetic; N=54 right notch equals the old solver to 5e-16.
* Additivity committed first (prereg_multiside.json, 26aabcc), hexw2 and hexs102, N=54 / 108, 11 configurations each:
    alternate sides    max 7.8e-3 / 2.2e-3      three sides at once  max 8.5e-3 / 4.8e-3
    adjacent, type C   max 9.1e-3 / 3.3e-3      adjacent, type B     max 2.3e-2 / 1.25e-2
* Type B is NOT always additive: for (kL,kR) = (15,42)/54, N·err grows (hexw2 .96, 1.49, 1.91; hexs102 1.08, 1.57, 1.95 at N=54,108,162).
  Other type B cases are clean 1/N.
* **Crossing rule** (found on hexw2, type B, 9 positions). s_L, s_R = critical points of the two dents, lifts as in rot.py:
    type B (left dent of frame 1, right dent of frame 0):  de = additive + ½ max(0, s_L − s_R)
    type C (right dent of frame 0, left dent of frame 2):  de = additive − ½ max(0, s_R − s_L − 1)
  I.e. once the points cross, the two s-terms cancel and only the reference-tentacle terms remain. Reading: the two dents are then joined
  by a direct path that no longer goes round the bubble (heuristic).
* BLIND (prereg_cross.json, 93313f3), hexs102, N=108, measured − additive vs predicted correction:
    crossed B: .04146/.04122, .03721/.03650, .07123/.07123;  crossed C: −.08828/−.08826, −.05345/−.05319, −.05783/−.05771, −.08746/−.08744
    not crossed (predicted 0): B(20,48) +.0120 (gap only −.02, slow), B(10,20) +.0022, C(30,20) −.0036.
  Largest miss when crossed 7.1e-4. Close to crossing convergence is slow: B(20,48) went .0177 -> .0120 and is not settled.
* Not tested: other pairs at a corner than types B and C; dents with d > 1 here; dents at O(1) distance from a corner. Not proved.

## 12.50 Why dents cancel past the crossing: one inverse-Kasteleyn entry, two competing terms; decay rate with no free parameter
* Exact (standard minor identity): let U = hexagon with the two outer strips added and no dents. The two-dent region R is U minus one white
  and one black triangle, so Z_R(θ)/Z_U(θ) = ± (K_U(θ)^{-1})(ρ,α), θ = twist round the gas bubble. (kernel.py asserts the set identity.)
* Heuristic (steepest descent on the double integral expected for K^{-1}, not proved): two terms.
    round-the-bubble term: saddles s_R, s_L separately, depends on θ;
    direct term: residue at u = v, exponent Φ_R − Φ_L. The non-rational parts of the two actions cancel, so this is a combination of
    dlog z, dlog λ, with its own critical point u* between s_L and s_R. It does not depend on θ (up to a fixed integer height shift).
  The residue is picked up exactly when s_L and s_R cross, and then dominates by exp(N r):
    **r = |∫_{u*}^{s_R} dΦ_R| + |∫_{u*}^{s_L} dΦ_L|**   (rate.py; nothing fitted).
* Consequence: past the crossing the law of the bubble height in R is that of U, shifted by an integer, up to e^{-rN}. So the positions of the dents
  drop out and only the strip (reference-tentacle) terms remain: this is the crossing rule of 12.49.
* Test 1, hexs102, the 9 positions of 12.49. θ-dependence of the ratio at N=54/108/162: crossed pairs decay (C(6,48): 1.7e-7, 1.6e-10, 1.7e-13;
  B(6,50): 2.1e-5, 4.4e-8, 3.6e-10); uncrossed pairs stay at .022, .069, .011. Rates agree with r, but scatter up to ~20% per step, which I attribute
  to k mod 3 changing with N (prefactor). These rates were measured before the formula was computed.
* Test 2, BLIND (prereg_rate.json, 2c12d31): 12 new crossed pairs, all k multiples of 3, hexw2 and hexs102. Measured with an assumed N^{-1/2} prefactor
  from N=108 -> 162: all 12 within 1.6% of r, 11 within 1%, 6 within 0.3% (r from .036 to .086).
* To make this a proof one needs: the double-integral formula for K_U^{-1} on U (periodic weights, strips added), steepest descent with a boundary
  saddle for each dent, and a non-vanishing leading coefficient of the direct term. None of these has been done here.

## 12.51 The crossing rule as a theorem on the Aztec diamond (crossing/PROOF.md)
* Literature: Kuijlaars 2412.03115 has the asymptotics of the orthogonal polynomials for his hexagon class but leaves the kernel to a follow-up paper. The Aztec diamond has an
  explicit inverse (Boutillier–de Tilière; Berggren–Borodin–George 2605.03896). Checked here for all 144 pairs at n=3 with generic angles (chk.py).
* Theorem (statement and hypothesis (H) in PROOF.md): for dents b, w at a corner, past the crossing Z(A')/Z(A) = J(1+O(√n e^{-n r0})), J an explicit single contour integral;
  before the crossing it is exponentially smaller than J. The crossing = two pairs of points on the outer oval start or stop interlacing. (H) is automatic for the two-periodic case.
* Check of the theorem, K^{-1}/J − 1 (jcheck.py): two-periodic, (p,r)=(1/8,1/8): -1.0e-3, -8.9e-6, -1.0e-9 at n=16,32,64; uncrossed pairs: -0.44 to -1.0, tending to -1.
* Bubble dependence (committed first, caf4570; hp.py): two-periodic, n=96->160: predicted .27137 .12227 .02507 .04901, measured .27149 .12209 .02519 .04886; (3/8,1/4), nearly
  critical, .0037 vs .0041. Unsymmetric weights: same decay plus a bounded oscillation in n (over 32->160: .298 vs .297, .149 vs .147, .043 vs .042, .065 vs .062);
  (3/8,1/4) and (1/2,1/8) there are too close to critical to test the rate. All 9 uncrossed pairs do not decay.
* The first run in double precision (aztec.out) was rounding noise and is superseded by hp.out; the predictions were not changed.
* Not proved: that the bubble-height law itself is unchanged (needs uniform kernel bounds along a path); the hexagon.

## 12.52 Bubble height: dents past the crossing change nothing (crossing/PROOF.md, Theorem B)
* Lemma (swap coupling): superpose tilings of A and A'. They can be coupled to differ only along one path P from b to w. So TV(h(f),h'(f)) <= P(P separates f from the reference arc)
  = |E h'(f) - E h(f)|: the whole law is controlled by a first moment. Holds for any planar bipartite graph, hexagon included. Exact enumeration n=3 (coupling.py): identity to 1e-12.
  So "direct" vs "round the bubble" (12.50) is literally on which side of the bubble P passes.
* Theorem B: on the periodic Aztec diamond, past the crossing, the law of the height at any face of (p,1)x(r,1) changes by O(e^{-n(r-eps)}).
* Hypothesis (H) of 12.51 is REMOVED. It fails in 86 of 900 crossed random cases (stress.py), but on 6 such cases J is still right with error e^{-rn} (hfail.py). Reason: the contour is a path
  minus its mirror image, and the piece that needed (H) lies on the real oval, where the two copies cancel.
* q(centre), n=8..32 (coupling.out, double precision): two-periodic (1/8,1/8) 1.5e-4 -> 9.8e-8, (1/4,1/8) 6.7e-4 -> 1.1e-5; uncrossed pairs do not decay. n is too small for a sharp rate test here.
* Bug found on the way: J evaluated in double precision, or with face offsets rounded to double, is wrong for lopsided angles (relative error 1.0 at n=48). Fixed with exact offsets (Jhp). The table in
  12.51 used the double-precision J, for n<=64 and mild angles; its errors shrink at the predicted rate, so it is not affected.
* hx.py checks conditions that the final proof no longer needs.
* Open: value of the shift before the crossing on the Aztec diamond; the hexagon; several angles per family; an independent reading of the proof.

## 12.53 Before the crossing: the shift is s_w - s_b; earlier work by Ciucu–Krattenthaler
* EARLIER WORK: Ciucu–Krattenthaler, arXiv 2308.06863: same dents, uniform weights, same dichotomy (segment b-w avoids / crosses the arctic circle). So the uniform case of Theorem A is theirs.
  Our crossing condition is tangency of the segment to the arctic curve; it matches the inscribed circle to 4 digits in the uniform limit (tangent.py).
* Theorem C (crossing/PROOF.md): (i) Z(A')/Z(A) carries the factor theta(z+s_w-s_b)/theta(z): proved. (ii) the discrete Gaussian keeps its scale and its shift moves by s_w - s_b: derived from Fay's
  identity plus Berggren–Nicoletti's moment method; their estimates near the arctic curve were not redone for the dented diamond.
* BLIND TEST (prereg_shift.json, ed3c745), |R| = |K_phi^-1/K_0^-1| at phi=2pi m/7, no free choice; phase needs one global sign, integer m = 0 throughout. Complex misfit at n = 32, 64, 128:
    two-periodic (1/2,1/2) .044 .019 .009; (3/8,5/8) .029 .015 .008; (5/8,5/8) .127 .070 .037; (3/4,1/2) .281 .123 .053;
    unsymmetric (1/2,1/2) .022 .031 .010; (3/8,5/8) .021 .032 .009; (5/8,5/8) .018 .036 .012; (3/4,1/2) .024 .036 .011 (not monotone in n).
  Exception: two-periodic (1/2,1/8), close to tangency (shift -.036): misfit .0014 .0023 .0020, small but not decreasing.
* K^-1 against (i) (fay.out): within 0.5-6.5% at n=128 and improving, except the same near-tangent pair (-30%).
* The law of the height at ONE face is not a pure discrete Gaussian (local gas noise is added, lawA.py); it cancels in the ratio R. Berggren–Nicoletti average over the facet for this reason.
* This is the Aztec counterpart of the hexagon formulas 12.44-12.48, where a dent moves the shift by half a difference of Abel images because the kernel there lives on the double cover.

## 12.54 Theorem C(ii) closed, on top of Berggren–Nicoletti's lemmas
* PROOF.md, Theorem C(ii), now has a written proof. New ingredients: (1) the dents move the whole gas facet as one block (coupling + exponentially small rank-one diagonal inside the facet), so only faces
  next to the facet boundary are needed; (2) the frozen parts of the cuts are deterministic and dropped; (3) one-point lemma: K^-1(x,w), K^-1(b,y) have one fixed simple saddle, so only a fold (Airy) integral is
  left across the arctic curve; (4) the rank-one term obeys the same product bound as BN's entries, so the sums converge, and Fay's identity replaces z by z'.
* Used as black boxes: BN Lemmas 3.4, 3.6, 3.7 and Section 4, and the Berggren–Borodin contours. Assumes BN's conditions on the weights and part of the facet edge in (p,1)x(r,1).
* Checks. onept.py (T=.4): rank-one diagonal inside the facet 1e-3 -> 3e-7 for n=16->40 at the centre; sum over the cut bounded (.158,.152,.127,.126); max*n^(2/3) bounded; E xi equal to 1e-4 across the facet at n=40.
  cov.py (T=.5, faces .24 apart): covariance of two facet heights against Var of the shifted discrete Gaussian, no free parameter. No dents and past tangency: .0070 vs .0070, .0693 vs .0694 at n=40.
  Before tangency it moves toward the prediction but is not there yet at n=40: t=.1: .1267/.1145, .1163/.1145, .1846/.2107, .2196/.2461; t=.3: .1738/.2269, .2215/.2269, .0236/.0328, .0354/.0558.
  Errors shrink roughly like 1/n or slower in this range; the sharper confirmation is the blind test of 12.53 at n up to 128.

## 12.55 Internal referee report on PROOF.md
* ERROR (serious, repaired): Theorem C(ii), Step 1. "E xi(f) - E xi(f') exponentially small, so xi is constant on the bubble" is a non sequitur (signed difference of two probabilities). onept.py and the "one block" check in 12.54
  tested only that difference, so they were no evidence for the claim. Replaced by a second-moment argument with a new Lemma 4 on pairs of points in the gas facet (interlacing of critical points on the inner oval).
  - A first repair without the interlacing distinction would have been wrong as well: the exponent is >= 0 for some pairs near different cusps (ref1.py).
  - Lemma 4(a) checked on all grid pairs for 12 weight sets: 0 violations (ref3.py). 4(b) is argued, not separately tested.
  - The original claim seems to be true: exact sampling, two-periodic T=.4, dents (1/2,1/2): P(path enters a radius-2 box at the centre) = .4036 .0783 .0147 .0013 .0000 at n = 8,12,16,20,24 (20000,8000,3000,1500,700 samples);
    the sampler reproduces the exact q within noise. A first attempt with Markov-chain sampling did not mix and was thrown away.
* GAP (repaired): Step 3 reused Theorem B's residue argument, which needs s_b, s_w in (a,beta); false for many uncrossed pairs. Fixed by sliding the contour across the angle, where the integrand has no pole.
* GAP (repaired): cusps of the facet were not excluded from the average in Step 1.
* Re-read without finding an error: Lemmas 1, 2, 3; Theorem A; Theorem B; Theorem C(i); the exponent n|Lam''|^3 >= c n^{1/2} in regime I; the rank-one bound against BN's product bounds.
* Not checked by me: BN's lemmas themselves; that their averages over the facet may include faces at distance n^{-2/3+1/100} from its edge (needed for A in Step 1; follows from their Lemma 3.8 by the same covariance argument).

## 12.56 Lemma 4(b) tested; rectangle condition removed; several dents (Theorem D)
* Lemma 4(b) (ref5.py, exact K^-1 in high precision, exact finite-n exponents, n=50,100,200). log|K| minus loop value, non-interlaced pairs: -11.2 -6.3 -11.8; -10.1 -7.4 -11.5; -5.62 -5.90 -7.21 (two-periodic, the cleanest);
  control pair (a): -3.27 -3.38 -3.64, as a loop term with prefactor n^{-1/2} should. log|K| minus the bound of (b) does not grow: ..., -5.30 -5.22 -5.79. Supports (b); the two unsymmetric pairs fluctuate a lot.
  (ref4.py, slopes with rounded positions, could not separate the two rates in (b).)
* Lemma 5: no condition on where the bubble sits relative to the dents. Theorems B and C(ii) extended accordingly. The blind tests of 12.53 at (5/8,5/8), (3/4,1/2) had the centre outside the old rectangle.
* Theorem D: k black + k white dents, all s_w < all s_b: shift = sum s_w - sum s_b. BLIND TEST k=2 (prereg_multi.json, 5e0627f; no free parameter), complex misfit n=32,64,128:
    two-periodic .0149 .0118 .0074; .0104 .0070 .0042; .0509 .0315 .0168;  unsymmetric .210 .118 .057; .164 .085 .053; .221 .118 .062.
  All six decrease by a factor 1.4-2.1 per doubling; still 5-6% off at n=128 for the unsymmetric weights.

## 12.57 Mixed dents (Theorem E), tangency (Theorem F), corner-side faces; all predictions committed first (6d64946)
* Theorem E: match crossed dents so that sum r_ij is maximal; matched dents drop out, the others shift the bubble by sum s_w - sum s_b. Misfit n=32,64,128 (no free parameter):
    two-periodic: .127 .070 .037;  .030 .016 .008;  .0051 .0034 .0023;  three pairs .473 .281 .159
    unsymmetric:  .018 .036 .012;  .019 .021 .007;  .012 .009 .005;    three pairs .208 .114 .085.
  The three-pair cases still have a large error at n=128. The case dents (1/8,3/8),(1/4,3/8) is a weak test (shift -.03, R close to 1 anyway).
* Corner-side faces (cornerq.py), the risky part of the extended Theorem B: q(f) for f = (a,a), a = .14 ... .5, dents (1/8,1/8): from 6e-4 (n=16) to 4-7e-7 (n=40) in the liquid region between dents and bubble; dents (1/4,1/8):
  7e-3 to 1-4e-4. Decays everywhere, as claimed.
* Theorem F (tang.py): at exact tangency (two-periodic, T=.63595, dents (3/8,1/4)) K^-1/J = .5631 .5453 .5321 .5262 at n=32,64,128,192; (value-1/2)*sqrt(n) = .357 .362 .363 .363. |R-1| = .0108 .0084 .0063 .0053.
  Near tangency the erfc formula has the right shape on both sides, with errors of order n^{-1/2} (.900 vs .884, .125 vs .100, .069 vs .058 at n=192).
* This explains the near-tangent pair (1/2,1/8) of 12.53, whose misfit did not decrease: |R-1| there is governed by erfc/n^{-1/2} corrections at these n.

## 12.58 Internal hostile read of Lemma 5 and Theorems D, E, F
* Theorem F(i): error term was too good. Corrected to O(n^{-1/2} + |s_b - s_w|) (the exponent n*Delta^2*(...) equals n*r only to leading order in Delta).
* Lemma 5: the choice "a not in N" was missing; without it the residue at a is counted twice.
* Theorem D: Lemma 1 for k pairs of dents was used but not stated (k disjoint paths, each from a black to a white dent; |h'-h| <= k). Added.
* Theorem E: no error found. Not covered: ties, tangent pairs in a larger family.
* None of these changes a stated shift or a numerical comparison.

## 12.59 Correction (invalid unsymmetric tests), higher genus, refined finite-n prediction
* **CORRECTION.** In 12.53, 12.56 and 12.57 the rows for the unsymmetric weights "gen" (T=.6, angles 0,.2,.45,.8) are NOT tests of the bubble height: the test face (1/2,1/2) lies in the rough region (gendepth.py; the facet's best point is
  (.64,.56) with gap only .078). They must not be counted as evidence. Same for the "gen" rows of the blind predictions prereg_shift, prereg_multi, prereg_mixed. The partition-function checks with "gen" (hp.out, jcheck, fay.out) do not
  use a face in the facet and stand. Replacement: unsymmetric weights "deep" (T=.35, same angles, t=.13, gap .169 at the centre), genbig.out and deepdents.out. These were run after the theory was fixed, not pre-registered.
* HIGHER GENUS. The proofs use only: an M-curve (folding by sigma onto a planar domain), two critical points of the action per inner oval, and Fay's identity. So they extend to any genus g>=1:
  the vector discrete Gaussian of all gas facets has its shift z in R^g moved by A(s_w) - A(s_b), A the Abel map. Also any number of angles per strand family.
* Test in genus 2 (genus2.py: real Schottky group; two facets; joint characteristic function at 5 frequencies; prereg badac6c, n=32,64,128 leading order). Kernel formula in genus 2: 1.6e-5 at n=3 (truncated products). Leading-order
  misfits (1/2,1/2): .015 .54 .32; (3/8,5/8): .013 .11 .024; (5/8,5/8): .006 .007 .002; (3/4,1/2): .020 .28 .10. So two pairs FAIL to look converged at leading order.
* Explanation, found after the fact but without free parameters (g2refined.py): each level k of the discrete Gaussian has its own saddle point. The induced factor is 1+O(|k+z'|^2/n) with a large constant, visible when z' is near a tie.
  Refined misfits at n=32,48,64,80,96: (1/2,1/2) .0072 .0020 .0023 .0054 .0007 (leading .015 .025 .657 .018 .010); (3/8,5/8) .0058 .0016 .0009 .0029 .0007; (5/8,5/8) .0500 .0013 .0004 .0009 .0007; (3/4,1/2) .0148 .0017 .0018 .0107 .0028.
  19 of 20 improve; (5/8,5/8) at n=32 gets worse (.006 -> .050), not understood.
* Same refinement in genus 1, two-periodic, n=32,64,128 (refined1.out): (1/2,1/2) .0053 .0012 .0001; (3/8,5/8) .0002 .0000 .0000; (5/8,5/8) .0128 .0032 .0008; (3/4,1/2) .0574 .0152 .0015.

## 12.60 Several dents again; the theory's integral without Laplace
* deepdents.out (valid unsymmetric weights): leading order passes for mixed/matched cases, but for two crossing pairs it is poor: (5/8,3/4),(3/8,1/2): .65 .52 .27; (3/8,5/8),(5/8,3/4): .059 .052 .069 (not decreasing).
* Reason: two s_w (or s_b) are closer than a saddle width and the integrand vanishes where they coincide; Laplace's method is not yet valid at n<=128.
* quadk.py: evaluate the 2k-fold integral on the vertical contours numerically, with the twisted theta sum. No parameter, no 1/n expansion. Misfits at n=128: between 1e-8 and 3e-5 in all 14 cases (1 and 2 pairs, two-periodic and
  unsymmetric "deep" weights); at n=32 at most 2.5e-3. This is by far the strongest check of the shift formula and of Theorem D.

## 12.61 The theory integral is exact up to e^{-kappa n}: high-precision test and proof (two-periodic case)
* 12.60 called the error "very small, apparently exponential" although some entries of quadk.out grow with n. That was rounding/quadrature in double precision. With everything in high precision and a real twist l=.7 (precise_run.py, precise.out),
  relative errors at n=16,32,48,64,96: two-periodic (1/2,1/2) 3.5e-5 1.9e-6 6.7e-8 2.4e-9 3.7e-12; (5/8,5/8) 3.3e-3 9.0e-5 3.6e-6 1.6e-7 4.1e-10; "deep" weights 5e-9 at n=64 and 1e-11 at n=96. Clean exponential decay in all 8 cases.
* Theorem G (PROOF.md): proof for two-periodic weights, central face, |l| small, one pair. Independent of Berggren–Nicoletti's lemmas. Not covered: "deep" weights, several pairs, l = .7, although the numbers suggest it holds there too.
* Checks: parametrix.py (error entries of the approximate inverse on the upper half of the axis, sampled): 7.0e-2 1.3e-2 2.5e-3 5.1e-4 at n=8,16,24,32; times e^{2Mn}: .28 .21 .16 .13. symcheck.py: ingredients of the lemma for T=.15...4.
* Two slips caught while writing: (1) assumed the inner oval always lies above the level of the dent (false; replaced by reflection); (2) first stated the error with kappa=2M; the single integrals decay at their own rate, so only "some kappa > 0".

## 12.62 Hostile check of Theorem G (Section 8 of the draft): full matrix P and error matrix, n <= 14
* sec8.py, sec8c.py, sec8d.py build P for the whole diamond (two-periodic, T=.5) and E = K_l P - 1.
* Confirmed: untwisted P is the exact inverse (6e-15); rows of E away from the axis vanish (1e-15 ... 1e-11); K_l^-1 = P(1+E)^-1; same-side entries of E are O(e^{-2Mn}); the part across f decays with the distance; row sums of |E| are bounded
  (.03 at l=.3, .10 at l=.7, .04 at l=.4i). So 1+E is invertible by the Neumann series even at l=.7.
* Confirmed: P(b,axis) e^{n(M+c_b)} and E(axis,w) e^{-n(c_w-M)} stay bounded for (p,r) in {1/4,3/4}^2.
* CORRECTIONS: (1) the orientation of the matrix twist has to be opposite to the one first coded; with the wrong sign the same-side entries are of order 1 and grow. The draft now states the orientation. (2) The row of the one white vertex
  next to f has one twisted and one untwisted edge; its entries do not decay with n but are local and O(l). The proof overlooked this row; the conclusion is unchanged.
* Remark added: several dents, all segments crossing, two-periodic weights: same proof.

## 12.63 The plain hexagon: height law proved in the one-angle class (hexproof/PROOF.md, Theorem H)
* Approximate inverse of the Kasteleyn matrix from three charts on the double cover; error only on three rays, exponentially small or local (hp_hex.out, steps.out, steps2.out).
* Theorem H: E e^{l h(f0)} = C(l) e^{l m_N} Th_l(z_N)/Th_0(z_N) (1+O(e^{-kappa N})), z_N = -t+N/2, |l| small, under two explicit inequalities in tau, checked numerically for tau=.1...1.
* Mechanism: the trace giving d/dl log det telescopes along a straight cut by Fay's identity; a double-pole residue gives d_l log Th_l(z_N).
* Exact determinants N=2...9 agree (twist.out; prediction committed first; sign and integer label are the only free choices).
* Dents on the hexagon boundary (dents_hex.out, dents_hex2.out; formula fixed but NOT pre-registered): R agrees with the double integral to 1e-9 (tau=.3), 1e-5 (tau=.45) at N=9 for 8 pairs; tau=.45,l=1 and three t: at most 6e-4 at N=9; without shift .29-.41. Numerical only.
* Related: van Horssen–Kuijlaars, arXiv 2611.24278 (18 Nov 2026), same model and same double cover: limit shape and rough-phase kernel. As far as I read it, no smooth-phase kernel and no height fluctuations. Must be cited.

## 12.64 One pair of boundary dents on the hexagon (hexproof/PROOF.md, Theorem I)
* Adjacent sides, both dents near the common corner (s_w < s_b): no change of the central height law. Otherwise (s_b < s_w, or opposite sides): discrete-Gaussian shift moves by (s_w-s_b)/2 on the double cover. Proof under explicit level inequalities (C1)-(C3), checked numerically for tau <= .8 (tau=1 except very near corners).
* PRE-REGISTERED RULE FAILED (b3c303d): regimes interchanged for adjacent sides. The formula P_l/P_0 passed in all 24 cases (N=9: worst 6e-4). Corrected rule tested after the fact only (regimes.out).
* levels_dent2.out: white column wrong (included a ray without single integrals); corrected in levels_dent3.out.
* Leading-order shift converges slowly (large 1/N constant), as in the Aztec case; level-wise saddles fix it (shiftlimit.out).

## 12.65 Level inequalities proved; several crossing pairs (hexproof/PROOF.md)
* (C1),(C2) proved for tau <= 1: Theorem H is unconditional there (|l| small). (C3) proved for tau <= 1/2 and dents at distance >= 4r/(1-r)^2 from the corners, r=exp(-2pi/(3tau)), and for tau <= 1 near mid-side. Partly interval arithmetic (ineq.py).
* Theorem J: several pairs, all crossing: shift moves by sum(s_w-s_b)/2, by Fay's identity.
* Two registered two-pair tests FAILED (pairs_blind, pairs_blind2; the first diagnosis, wrong lifts, was itself wrong). Cause: ill-conditioned 2x2 determinant for odd N at those t. Third registered test, well-conditioned N, passed (12/12, <= 4e-5 at N=10), but it hardly tests the shift itself.

## 12.66 Mixed dents on the hexagon (Theorem K, hexproof/PROOF.md)
* Rule: match near pairs so that the sum of r is maximal; matched dents drop out; the rest move the shift by sum(s_w-s_b)/2. Proof by expanding det(I+G). Same range as Theorem I; ties excluded.
* First registered test (mixed_blind) MISSED its criteria in part and was insensitive. Second one (mixed_blind2, tau=.6, t tuned by the rule) passed: misfit <= .017 at N=1024, competing matchings with another limit .062-.332. Large-N part uses the entry formula, not exact solves.
* Lemma on the size of the single integral: closes a gap in Theorem I, step 2.

## 12.67 All twists (Theorem L, hexproof/PROOF.md)
* The restriction to small twists is gone (hexagon, tau <= 1; dents in the range of Theorem I): analytic Fredholm gives one good large real twist, convexity of log E e^{l h} bounds everything below it, three circles carries the exponential error over. Convergence in total variation, exponentially fast.
* The local factor C is entire and the same for even and odd N. Registered test: passed for tau=.3, .45; tau=.6 missed the threshold (1.41e-3 against 1e-3 at N=8,9), still falling (4.7e-4 at 11,12).
* The central height is log-concave at every N (four functions theorem).
* c_j >= 0 (independent local part): numerically true here, proved in 12.68.

## 12.68 The height field near the centre is gas field + independent discrete Gaussian (Theorem M, hexproof/PROOF.md)
* h(f) = L + Y(f) jointly for all faces near the centre; L exactly discrete Gaussian, independent of Y; Y is local and does not see N. So c_j >= 0 (question left in 12.67) is proved. Dents change only the parameter of L.
* Mechanism: averaged heights = L + constant; generating function e^{al+vl^2/2} times theta ratio; L integer => periodic => v = 0.
* Registered joint test: structure confirmed (common part needed: .11 against 1e-5); the registered decay rate failed for tau=.6.

## 12.69 Hostile read of Theorems H-M (hexproof/PROOF.md, Addendum)
* Three omissions, all repaired, no statement changed: (1) rows on the straight cut had no stated weight (exact identities supply it, cutweights.out); (2) dents: bound for the near columns K^{-1} was not stated; (3) Theorem M, step 4: two limits (spacing, number of faces) without control. Now consecutive faces, one limit; avg_check.out.
* Literature. van Horssen-Kuijlaars 2611.24278, second half now also checked (machine summary): no smooth-phase kernel, no height fluctuations. Berggren-Nicoletti 2502.07241 already have, for Aztec diamonds, GFF + independent discrete Gaussian on the liquid region: our splitting is the hexagon, gas-region, exponentially accurate counterpart; do not present independence as a new phenomenon.
* 2508.04938 (perfect t-embeddings of doubly periodic Aztec diamonds) conjectures that cusp locations encode the shift of the discrete Gaussian. To compare with our dent shift.

## 12.70 Conjecture of Berggren-Nicoletti-Russkikh on cusps proved (cusps/PROOF.md, Theorem N)
* CORRECTION to 12.69: "cusp locations" there means light-like cusps of the limiting t-surface in R^{2,2}, not cusps of the arctic curve. The remark about dents and arctic cusps does not apply.
* Their Remark 5.23 (2508.04938v2): the cusp apices determine t. Proof for all genera of their (2 x l) family: apices -> four vectors grad log th(t+u(p)-u(q)) - grad log th(t) -> zero divisors by Fay -> D_{q0} as positive part of a difference -> t by the Abel map. Embedding of the torus, explicit recovery.
* Test in genus 2: 20/20, error <= 2.2e-4; control with one vector gives exactly the expected 4 candidates.
* A web search (22 Dec 2026) found no earlier proof.

## 12.71 The limiting t-surface determines all weights (Theorem O, cusps/PROOF.md)
* End-to-end test of Theorem N on real (2 x 3) Aztec weights: apices integrated directly, divisors recovered to 7e-13 (12/12). The proof no longer needs Corollary 5.21 of the paper, only its definitions and Lemma 5.18.
* Stronger: curve + a + cusps determine every (alpha_i,beta_i) up to one common factor (gauge). Elementary: interpolate the transfer matrix from the divisor, then peel factors at z=1. Rebuilt weights agree to 2e-13 (12/12).

## 12.72 Perfect t-embeddings are expected height changes; cusps for general weights (Theorems P, Q, cusps/PROOF.md)
* Theorem P (any planar bipartite graph with outer degree four): T = s[a(D00-D11)+i(D01-D10)], O = (a+i)[-a(D00+D11)+i(D01+D10)], D_ij(f) = change of E h(f) when w_i, b_j are removed. Proof: Schur complement. Checked edge by edge to 5e-15 on 5 random weighted graphs.
* Theorem Q (Aztec diamonds with Fock weights, any genus, one angle per family, no periodicity): in gas facet i, D_{x,y} = displacement of the i-th mean of the discrete Gaussian when z_n moves by u(y)-u(x), mod Z, error e^{-cn}. So the cusps are the dent shift for corner dents, and they determine z_n.
* Registered genus-2 test FAILED at facet 2 (.28). My first explanation (slow convergence) was wrong. Cause: facets() has the vertical coordinate reversed, the test face was outside the facet. Corrected face, same formula: 3e-4 ... 5e-4 at n=32. Older genus-2 tests use 1-Y and are fine.

## 12.73 The t-surface for general Fock weights (Theorem R, cusps/PROOF.md)
* Aztec diamonds with Fock weights, any genus >= 1, one angle per strand family, no periodicity: (T_n,O_n) follows an explicit maximal surface S_{z_n}, error O(n^{-1/2}) in the liquid region, e^{-cn} in gas and frozen regions. a_n^2 is an exact ratio of theta functions at every n. The surface depends on n only through the discrete-Gaussian shift z_n, and its cusps determine z_n.
* Proof is self-contained (Fay, maximum principle for the contours, degree argument for space-likeness). Condensed; no outside check.
* Registered bound for the liquid error MISSED in genus 1 (2.24, 1.88 against 1.5); rms error times sqrt n stays bounded up to n=96. Genus 2 later run: rms*sqrt n .34 -> .20, block means .079 -> .012 (n=12..44).
* Exact finite-n formula checked to 2e-15 (n=5).

## 12.74 Several angles per family: general (k x l) weights (Theorem S, cusps/PROOF.md)
* Theorems P-R carry over. Only the four outermost strand angles, the curve and z_n enter the surface; other angles only move the critical point map. Quasi-frozen regions collapse to vertices of the rhombus. Zero count P+2g-2 = (P-4) + 2g + 2, contour argument by families.
* Registered test (multi.py) passed for a_n, frozen, liquid; the quasi-frozen part was not reached by its sample and was tested later with other weights (multi4.py): 5.7e-3 -> 3.6e-4.
* Not covered: genus >= 2 with several angles numerically; strands whose families are not separated on A_0 do not occur for positive weights.

## 12.75 Hostile read of Theorems N-S (cusps/PROOF.md, Addendum)
* No false statement found. Repaired: sources for "all periodic weights are Fock" (2112.12622, Thm 49 + Rem 50.2; nodes allowed) and for the inverse Kasteleyn matrix (Boutillier-de Tiliere 2405.20284, must be cited); reduced versus original corner vertices; contours through angles and ovals; homology; gap in gas regions; rounding.
* Space-like check: genus 1 fine; genus 2 showed small negative values, traced to truncation (spacelike2.out).
* Registered genus-2 test with several angles per family passed.

## 12.76 Perfect t-embedding of the weighted hexagon (Theorems T, U, hexproof/PROOF.md)
* Theorem T: explicit perfect t-embedding for every regular hexagon with 120-degree symmetric weights; boundary hexagon equilateral with alternating angles, non-convex for some weights. Checked at N=4-6 (areas, boundary) to 1e-15.
* Theorem U: one-angle class, tau <= 1: gas region -> cusp at the centre; shape and origami value depend on the parity of N. Registered test passed (centre 2e-15 at N=20).
* Liquid region: Theorem R's formula on the double cover with six marked points; rms*sqrt N about .15; numerical only. Registered block-mean criterion failed (faces at the arctic curve), a later one too (they fall like N^{-1/2}).

## 12.77 Liquid region of the hexagon (Theorem V, hexproof/PROOF.md)
* The approximate inverse works in the liquid region: local statistics, height changes Delta_ij and the limiting t-surface (one per parity of N), under two level conditions (C4),(C5) checked on grids for tau = .3 ... .85, NOT proved. (C5) fails near mid-sides from tau about .9; coarse grid had missed it.
* Edge probabilities checked against exact values (rms*sqrt N about .2). Limiting surface: conformal, space-like numerically.
* van Horssen-Kuijlaars have the rough-phase kernel for all parameters; our part (1) overlaps with theirs. Formulas not yet compared.

## 12.78 Conditions (C4),(C5) proved (hexproof/PROOF.md)
* Theorem V (liquid region, t-surface of the hexagon) now holds for 0 < tau <= .8645, with one cited input: van Horssen-Kuijlaars Theorem 3.3 (four zeros on the bounded oval). Threshold tau_0 = .8648 from an explicit series; above it only our bound for the local terms fails.
* Their differential is 3 dF_x with x=(xi1-xi2,-xi1,xi2): same critical point, so our local limit agrees with their Theorem 3.9 (same Gibbs measure).

## 12.79 Hostile read of 12.78, and what happens above tau_0
* Gap found and closed: (C4) in the gas region had no proof. Now proved in hexproof/PROOF.md.
* edgeprob.py used white faces (coordinate sum -1) as points x; corrected and rerun.
* The bound e^{N(L-c)} is not attained: the error keeps decreasing above tau_0=.8648. Conjecture: size N^{-3/2} e^{-2MN}. Registered blind test: 2 of 4 rates within tolerance, 2 missed (one by .0002). Not proved.

## 12.80 Sharp error bound (hexproof/PROOF.md, last section)
* The cancellation above tau_0 is explained: the local part of the error lives on the piece of the line inside the eta circle, so its maximum is at the crossing point, where F=c. Product of the two factors is e^{-2MN} exactly. (C5) is not needed.
* (C4) proved for all tau<=1 (own lines + reflection). So the local statistics of Theorem V hold for 0<tau<=1. The t-surface for .8645<tau<=1 still uses a side condition on gas points, checked numerically with a wide margin.
* Tested: both factors separately against their bounds, tau=.7 and 1.

## 12.81 Hostile read of 12.80; Theorem V complete for tau<=1
* One false sentence (which side of the pole the path takes), repaired by a residue argument on the torus.
* Side condition on gas points proved: Z>=0 by the middle lines, H<U by concavity of F on the inner oval (explicit Fourier series, three one-variable inequalities at tau=.86).
* Theorem V (local statistics, Delta_ij, limiting t-surface) now holds for all 0<tau<=1, with van Horssen-Kuijlaars Theorem 3.3 as the only outside input. Strict space-likeness still numerical.

## 12.82 Theorem W: strict space-likeness (hexproof/PROOF.md)
* The metric of the limiting hexagon surface is a product of two triangle areas; zero counting on the torus shows that neither vanishes. Valid for all tau>0 and all shifts z.
* T maps the liquid region one-to-one onto the boundary hexagon minus its centre (degree argument), also for non-convex hexagons. So the surface is a graph.
* With Theorem V: the whole surface statement for the one-angle hexagon, 0<tau<=1, is proved (input: van Horssen-Kuijlaars Theorem 3.3). Not checked by anybody outside the project.

## 12.83 Complete hostile read of hexproof/PROOF.md
* No error found in H-M, T, U. The input from van Horssen-Kuijlaars (Theorem 3.3) is replaced by two short lemmas with proofs; the frozen region's description (previously quoted) is proved as well.
* Theorem V': the exponent is -(2M-delta) for every delta>0, not exactly -2M with a polynomial factor.
* File now has a reading guide; superseded passages are marked.

## 12.84 Hexagons with unequal sides (unequal/)
* Prediction registered, then tested by exact determinants: the central height is the same gas constant times a discrete Gaussian with z = -t + (1/2) sum(p_k A_k - q_k B_k). Correct to 1e-6...1e-13 for sides changed by 1 or 2. One secondary clause failed (error not smaller at N=11 in two cases).
* Theorem X: proved for hexagons close enough to regular (delta(tau) not explicit). The proof of Theorem H carries over because the gap is open.
* Range: my criterion (six critical points) was wrong as stated; a positive gap on the inner oval is what matters, boundary open.

## 12.85 Unequal hexagons: explicit threshold (unequal/)
* kappa = D(0)/|D(2/3)| in (2,3). Theorem Y: for sides (1,1,1+rho), tau<=.95, the height law with the shift formula holds for all rho < kappa-2 (tau=.3: .604; tau=.45: .424). For (1,1,1-rho): rho < 2(kappa-2)/(kappa-1).
* Conjecture: the exact range is "six sign changes of log|R| on the inner oval". Registered test: 8 of 8 claims passed, decay rates agree with g to 1-19 percent; beyond the threshold the error does not decay.

## 12.86 Beyond the threshold: two gas regions (unequal/TWOGAS.md)
* Sides (N,N,2N): two gas regions with a liquid centre. Joint law of the two gas heights: a correlated two-dimensional discrete Gaussian, one matrix Q for all N and t.
* Sum rule Q11+Q12 = 2 pi/tau: registered at 2%, passed at both tau; .06-.3% in the later, cleaner run. Other registered criteria (fit quality) failed; the clean fit is exploratory.
* Open: derive Q11-Q12 and the shift from the genus 2 double cover.

## 12.87 Two gas regions: complete formula, blind test passed (unequal/TWOGAS.md)
* The matrix Q and the shift come from a genus 2 double cover whose branch point is determined by the sides. No free parameter.
* Registered blind test on three new shapes, two with three different sides: joint law of the two gas heights within .001-.002 in total variation; alternatives .02-.5. All criteria passed. Not proved.

## 12.88 Theorem Z: the branch point exists and is unique (unequal/BRANCH.md)
* For every tau>0 and every hexagon shape: either log|R| has six sign changes on the inner oval, or there is exactly one admissible branch point (or the shape is on the curve between). The branch points parametrise the shapes beyond the threshold one-to-one.
* Proof by zero counting, a local deformation argument and a winding number. Not yet given a hostile read. The two-gas law itself is still a tested conjecture.

## 12.89 The inverse Kasteleyn matrix with two gas regions (unequal/KERNEL2.md)
* Explicit approximate inverse on the genus 2 cover: Szego kernel times sqrt(du)sqrt(du), no free constant. Against exact inverses (N=8...20): error 9e-6 in a gas region, 2e-5 between the two gas regions, .001-.01 in the liquid, order 1 only where the three charts meet (predicted).
* Plan for the proof of the two-gas law; the new ingredient is a smooth parametrix at the centre. Nothing proved yet.

## 12.90 Two gas regions, steps 1 and 2 (unequal/KERNEL2.md)
* Step 1 proved: the integrand on the genus 2 cover is single-valued exactly for z=-t(1,1)+N(H,-H); KP=1 inside charts.
* Step 2: the right level condition (C4') found (contact with the holes is allowed; my first version was false). Checked at 180 liquid points; not proved. Given it, and that the two minimal poles are the ones that merge (C4''), the gap on the rays follows by a topological argument.

## 12.91 Theorem D: types on the genus 2 cover (unequal/KERNEL2.md)
* The components of the sublevel sets merge only at c(x) and c_0. Comparing F(c(x)) with F(c_0) decides which poles are isolated. Proof by counting; the unproved condition (C4'') is no longer needed.
* The gap on the junctions is exactly F(c_0)-F(c(x)) > 0, and the weight (c+lambda)/2 makes the double part of the error matrix small for all pairs of junction points. Checked: 199 of 199 points.
* Open: local terms, frozen and gas points, the centre.

## 12.92 The centre (unequal/KERNEL2.md, step 3)
* Lemmas E, F: at the triple point the saddle, the critical value, the amplitude and the type-dependent 1/N corrector are all smooth in x. The cancellation of the singular factors needs exactly the sqrt(du) in the kernel. Residual O(N^-2) uniformly, also at the centre (checked to N=320).
* Entries near the centre against exact values: errors .43 -> .10 (N=12 -> 36), nothing adjusted.
* Two-gas law: the obstacle is removed, but the gluing estimate, local terms and outer charts are not written.

## 12.93 Two gas regions: charts on the whole hexagon, the join (unequal/KERNEL2.md)
* Theorem D' (merge levels in frozen and gas parts, c- <= c+) and Lemma G (partition into charts reaching the right sides) proved.
* Join at the centre: estimate O(N^{-1/3}) written as a detailed sketch.
* Left: a bound for the local (residue) terms on the interfaces. Tested only for N=8, 12.

## 12.94 Local terms (unequal/KERNEL2.md, Lemma H)
* Bound for the residue terms on the interfaces proved by a homology argument on the base curve (conjugation symmetry; two integer counts). Checked on 200 random pairs: 163 of 166 counts as claimed, 3 not resolved by the grid.
* So the inverse Kasteleyn matrix with two gas regions is complete up to two standard expansions; not yet re-read.
* Correction: the last step to the two-gas law is not routine. It needs the twisted matrix, whose kernel is not single-valued along the holes. Open.

## 12.95 The twisted matrix (unequal/KERNEL2.md, step 4)
* The twist is produced by the contours: level curves can pass a hole on two sides, the two versions differ by an exponentially small loop times (e^l-1), and one turn round a gas region gives the factor e^l.
* The trace then gives the two-dimensional discrete Gaussian with Q and z. Every step of the two-gas law now has an argument; four points are not written in detail, and nothing in steps 2-4 has been re-read.
* Numerical test of the twisted formula: 4-8 times better than no twist in 5 of 6 cases, inconclusive in one.

## 12.96 Hostile read of step 4: an error (unequal/KERNEL2.md, end)
* The twisted approximate inverse has local terms of order 1 along the whole routing lines, not only near the gas centres. Step 4 had overlooked them.
* Repaired for one hole at a time (Lemma I: a distance d from the inner oval, a weight that is strictly Lipschitz for it, every line drawn twice). Numerically a common weight for both holes exists on samples in four cases.
* Real gap: chart interfaces with a twist. The simple weight argument fails there in two of four cases. The two-gas law stays a conjecture; the blind test and the untwisted inverse are not affected.

## 12.97 The interfaces with a twist (unequal/KERNEL2.md, end)
* Local terms on chart interfaces occur only when the free arc of a hole lies in the column's component. Two of the three interface cells at the centre have them, one per hole.
* Lemma K: they can be removed by doubling the line with an offset weight, if the slope of the weight is that of an interior point of the amoeba hole. For straight interfaces this is one inequality (T), true in 8 of 8 cases.
* A common weight for all rows (interfaces, both holes) exists on samples in 4 of 4 cases. The earlier failure (weight2.out) came from assuming terms that do not occur.
* Open: these N-free inequalities in general, the partition with routings, the centre with a twist.

## 12.98 The inequality (T) (unequal/KERNEL2.md, end)
* Equivalent form (T'): the zero level line of F_0 from the branch point to the hole starts in a direction whose straight continuation in the amoeba hits the hole.
* In many shapes no level line reaches a hole; then there are no bad terms at the centre and nothing is needed. (Correction of 12.97, which assumed the other case.)
* True at all 2711 scanned branch points where it is needed, tau from .15 to 1.8; the reserve is small at the edge (a fraction of a degree). Not proved: my attempts by zero counting and by convexity do not decide it.

## 12.99 Hostile read of steps 2, 3, Theorems Z and W (unequal/KERNEL2.md, end)
* No error found in Theorem Z, Theorem W, Theorem D/D', Lemma G. Three repairs in the join: columns need the dual partition; a strict form of Lemma H; the explicit kernel must be used without its scalar corrector near the diagonal, and then no uniform saddle expansion with a pole is needed.
* Theorem AA: the (untwisted) inverse Kasteleyn matrix for every hexagon beyond the threshold, error O(N^{-1/3}); corollary: local statistics (liquid, also at the centre; two gas regions; frozen). All steps written; the repairs are not re-read yet.
* Check: residual of the explicit kernel is 3/r^2, uniformly up to N=2560 and at the branch point.
* The two-gas law is still a conjecture (needs the twisted matrix).

## 12.100 Theorem AA rewritten as one proof (unequal/THEOREM_AA.md); second reading
* The second reading found two problems and one false step. (1) The weight on the interfaces conflicted with the estimates in the central disc; the weight c+ alone works everywhere and is simpler. (2) Columns close to the centre must not use the level contour of w; an explicit amplitude replaces it, with two scales.
* (3) The corollary overlooked a term for gas points. The inequality that would remove it is false (gaslip.out). It is absent if the interfaces avoid the gas regions (J0): true in 11 of 11 shapes, not proved. Liquid and frozen points and Theorem AA itself do not need this.
* KERNEL2.md is now marked as a log.

## 12.101 Gas regions: condition (J0) is false, replaced by (J1) (unequal/THEOREM_AA.md, section 5)
* Correction of 12.100: chart interfaces cannot always avoid the gas regions. Scan over all branch points: 116 failures at 1440 points, all near the threshold. The 11 shapes tested before did not include such a case.
* Attempted proof of (J0) by counting sign changes of c-lambda along the gas boundary: fails, there can be 4 or 6 (signs_oval.out; counts above 8 at tau=.15, .3 are numerical noise).
* Weaker condition (J1): crossing is harmless where c-(x) < lambda(x')+d(x,x'). The set to be avoided is convex. A path exists in all 23 blocked shapes tested. Not proved.
* Statements for liquid and frozen points, and Theorem AA, do not depend on this.

## 12.102 Condition (J1): attempts at a proof, exhaustive test (unequal/THEOREM_AA.md, section 5)
* The set Z_x to be avoided is convex, but not empty in the cells, and in rare cases (75 of 23608) it reaches both sides of a crossing strip. So neither "Z_x misses the cells" nor "Z_x touches one side" can be the lemma.
* Relaxation: inside a gas region the interface may leave the cell, because the jump between two charts solves K u=0 everywhere.
* Exhaustive test on 27 blocked shapes: 89322 gas points, 2576 contacts with a strip, no cut. (J1) stays unproved.
* Tried without result: counting argument along the segment from x' to x (the levels c- and c+ cross zero in a way that the count allows); propagation of the bound from the edge of the gas region (needs the same false inequality between edge points).

## 12.103 Two-gas law: a complete candidate proof (unequal/THEOREM_BB.md)
* The local terms of order 1 on "bad" interfaces are solutions of K u=0 and can be subtracted; done consistently ("minimal linking") the conditions (T), (T') are not needed.
* The partition with routings follows from a compactness argument. The centre is as in Theorem AA.
* What remains is one inequality on a segment in each gas region. It holds near a cusp (Lemma 2, proved; checked on 1280 segments, ratio <= .45), and such cusps always exist (Lemma 1).
* Refuted on the way: "P' n Q is connected" (0 of 113).
* Status: written once, not re-read, Lemmas 3 and 4 not tested. Still to be called a conjecture.

## 12.104 Two-gas law: first hostile read of the candidate proof (unequal/THEOREM_BB.md, section 6)
* Test of the main consequence with exact twisted inverses (N=18, 24, 30; six columns, three on "bad" pieces): size .6-1.9 in the predicted gauge, the same as without twist. Uncancelled bad terms would give 700-80000 at N=30.
* Lemma 3 simplified: K annihilates beta_b(u) pointwise, so double integrals over fixed crossing level curves are small solutions at once.
* Repaired: columns inside a gas region (target coefficient from the untwisted case); the trace has a universal constant of order 1 that cancels, not an error 1/N.
* No fatal error found. Still my own read only.

## 12.105 Two gas regions: second version of the proof, around the local kernels J(p) (unequal/THEOREM_BB.md)
* Master formula: double integral over two crossing cycles + J(p) at every crossing. It depends only on the classes of the cycles, K acts on it by the intersection number, and it is bounded by the levels. All homology counts disappear.
* Columns in gas and frozen regions: the local kernel with a cutoff is enough, because phi=(c+ + c-)/2 is strictly Lipschitz for the exponent of the gas kernel (Lemma 3). So the conditions (J1), (T'), and the cusp condition are not needed. The gas statistics are unconditional, and the law of the two heights is claimed for all gas points.
* Checked numerically: K J(p)=delta and |J|<=C|f(p)| (jkernel.out). Read only by me. Weakest point: constants in the trace step are taken over from the one-gas proof.

## 12.106 Two-gas law: test at non-central points, trace constant, all l (unequal/THEOREM_BB.md)
* Registered blind test at non-central gas points (blind3): passed for three shapes, total variation .001-.004, alternatives 8 to 495 times worse.
* Trace constant recomputed from the edge identity and the motion of the saddle: exactly 1/(2 pi i). A mixed saddle term had been forgotten; it is o(1).
* Extension to all l (convexity, normal families), so convergence in law; periodicity gives the shift exactly.
* The points where the arctic curve touches a side, and columns near the centre, are treated.
* All steps of the proof are now written. Not checked by anybody outside the project.

## 12.107 Two-gas law: direct test of the master formula (unequal/THEOREM_BB.md, section 2)
* The invariance of (double integral + J at the crossings) under moving the contours, tested on the genus 2 curve with twists: intersection numbers +-1.000; values constant to 1e-3 or better in 13 of 16 comparisons although the integral alone changes completely; two exceptions are the predicted ones (contour on the other side of c_0), one is still converging in the step size.
* Hostile read of sections 3-6: no new error; two points made explicit (exact columns near f_j, side of c_0).

## 12.108 Two-gas law: the twisted formula against exact inverses (unequal/THEOREM_BB.md, section 2)
* 37 liquid entries at N=18, 24 with N|lambda-c| > 2.5, three twists: median relative error .006; 46 large twist effects (-4.2 ... +3.1) reproduced with median error .007, correlation .9996. This replaces the inconclusive comparison of 12.107.
* The programs lost the saddle in many first attempts (wrong sheet near c_0, points that are not liquid); those pairs are counted as skipped in the file.
* Not to be done here: polygons with macroscopic notches.

### 12.109 Threshold where one gas region splits into two
First registered formula (unequal/pinch.md): FAILED in all 12 cases (two independent Selberg integrals; wrong power).
Corrected formula (unequal/pinch2.md), registered at b77214b on 8 new shapes with three different sides, tau = .35, .45, .55: PASSED. Largest error .0008-.0032; two-gas law .0028-.0322; one-gas law .05-.46. No free constant.
 weight(j) = G(j+1) (2 pi)^{-j/2} (2 e1^2 |F''(th)|)^{-j^2/2} e^{-2F(th)j}, j = number of paths through the neck.
In one of the 8 cases, (21,29,35), the two-gas law is as good as the new one (.0028 against .0030).
Limits: only j = 0, 1 are really tested; for j >= 2 the errors at N = 12-20 are .01-.03 and the two-gas law is better. The formula is a conjecture: the tie between the points near th and th+1 is not derived.

### 12.110 The tie explained; threshold law without expansion
The tie eta = zeta+1 of 12.109 comes from summing the products f_eta(w) g_zeta(w) over the whole cut through the neck: the sum is a delta function there. This turns det(1+E) into a Fredholm determinant on one loop, and its j-th term is a contour integral W_j (unequal/pinch3.md). Derivation is a sketch.
Registered at 8a22da9 on 6 new shapes, exact determinants: PASSED. Error 1.7e-6 to 1.8e-4, always below .3 e^{-gap}; two-gas law 22 to 6500 times worse, expanded formula 36 to 700 times worse.
 (14, 18, 28): 5.6e-05 (allowed 3.1e-04); expanded 2.0e-03 (x36), two-gas 1.6e-02 (x286)
 (17, 21, 35): 1.8e-04 (allowed 6.0e-04); expanded 2.0e-02 (x111), two-gas 5.0e-03 (x28)
 (21, 29, 41): 5.7e-06 (allowed 2.8e-05); expanded 1.2e-03 (x211), two-gas 1.5e-02 (x2632)
 (19, 23, 39): 4.0e-05 (allowed 3.3e-04); expanded 1.7e-02 (x425), two-gas 3.7e-03 (x92)
 (20, 24, 38): 1.7e-06 (allowed 1.9e-05); expanded 1.2e-03 (x706), two-gas 1.1e-02 (x6471)
 (20, 26, 40): 1.4e-04 (allowed 5.2e-04); expanded 1.2e-02 (x86), two-gas 3.1e-03 (x22)
Open: the ends of the cut, the other parts of E, two twists at once; large j.

### 12.111 Inverse matrix at the threshold: Theorem CC (candidate)
unequal/DRESSED.md. The kernel S is dressed on one loop through the neck; the jump of the new kernel removes the critical loop from the error on both rays (Lemma 2). Level conditions follow from Theorem Y (closed cone). [Corrected in 12.113: this reaches the threshold only for two equal sides.]
Exact inverses: error 1e-5 ... 2e-12 (rounding), falling with the size; without dressing .85-.95 for tau=.4. Not registered in advance.
Open: condition (D) with written constants; the law of the two heights (twist) - only the inverse is done.

### 12.112 Law of the two heights at the threshold: Theorem DD (candidate, last step sketched)
unequal/THRESHOLD.md. Twist at a gas centre instead of the neck: the jump factor must be 1 on one side and e^L on the other (Lemma 3). Trace: d_L log(Th_L D_L) (Lemmas 4, 5; exact identities, checked to 8 digits). Joint law by a determinant on the cut through the neck (sketch).
Numerics for Lemma 3: clear on (18,18,13) at the gas centres (1e-4 and 6e-6 against >= 4e-2), but the scan over 7 shapes does not separate the factors everywhere; see the file.
Open: norms and tail estimates in step 4; condition (D) with constants.

### 12.113 Positivity (Theorem EE); a correction
unequal/POSITIVE.md. The convolution S_L(u,u'+1) on the loop has the eigenvalues 1/(e^k+e^{L-k}) (contour argument, checked to 1e-12). For two equal sides the weight G is >= 0 on the loop, so D_L = prod(1+lam_n) >= 1 and the number of paths through the neck is a sum of independent Bernoulli variables. Condition (D) is proved there, and the range extends to Phi_3 >= -eps N, linearly into the two-gas region.
CORRECTION: 12.111 claimed three different sides at the threshold. Wrong: the hypothesis on Phi_3 does not reach F(th) = 0 for unequal sides. Repaired only for |a_1-a_2| <= eps N (Lemma 8).
Open: general sides; step 4 of THRESHOLD.md; are the eigenvalues always positive?

### 12.114 Step 4 written out: joint law at the threshold for two equal sides
unequal/STEP4.md. On the cut between the two gas centres the inverse is gas inverse + one critical double integral; the determinant becomes gas factor * det(1+XQ) on the loop, X = M/(1+M), and Q = (e^mu-1)*identity up to exponentially small end terms (contour shift). Hence D_L(e^mu)/D_L(1).
Checked from the definition on 15 shapes: errors fall with d and N, 1e-5 to 1e-3 at the larger sizes. The simple saddle estimate of the rate is exceeded once ((44,44,33)).
Theorem DD is now a complete candidate proof for two equal sides, Phi_3 >= -eps N, gas points at small distance dN from the neck. Weak points listed in the file. Open: unequal sides; explicit constants; gas points far from the neck.

### 12.115 Hostile read of the threshold chain
unequal/REFEREE_THRESHOLD.md. One labelling error corrected (f_1, f_2 exchanged in STEP4.md, with the charts of Lemma 9); a missing argument added in step 3 (the contour shift does not cross the pole of H); the bound of (1+gB)^{-1} is now a localisation argument, checked numerically; the propagation to all L needs eps small against kappa. No step was found false after 12.113. The read was done by the author of the proofs.

### 12.116 One gas region for all shapes: reduction to one inequality
unequal/ONEGAS_ALL.md. Because F_x(u)-F_x(u+1) = 2F(u) for every x, six sign changes of F force at least four critical points of F_x on the inner oval for every x (Lemma 12, proved). So the one-gas structure holds for all shapes up to the threshold, also with three different sides.
The law itself (Theorem FF) is reduced to inequality (W) on the boundary of the gas region. Test: true in 98 of 98 random shapes with six sign changes, false in 236 of 236 with two. Not proved.
Positivity of the eigenvalues of M_L for unequal sides: no proof found; not needed near the threshold.

### 12.117 Inequality (W) proved (Lemma 14)
unequal/ONEGAS_ALL.md. If a maximum lies below a minimum at a gas point p, then {F_p < c} is one arc, of length < 1 for all c between them or > 1 for all c; the type cannot change along a path, and the two ends of the path exclude the two types. Uses only F_x(u)-F_x(u+1) = 2F(u) and the six sign changes of F.
So Theorem FF (one gas region, all shapes with six sign changes) no longer has an extra assumption. Left: line-by-line adaptation of THEOREM_BB.md. Numerically no such inversion occurs at all before the threshold.

### 12.118 Theorem FF: one gas region, all shapes (candidate proof)
unequal/ONEGAS_PROOF.md. THEOREM_BB.md adapted section by section to the unbranched double cover: no disc round 0, so the errors are exponentially small; trace by exact telescoping instead of a saddle expansion; Lemma 14 strict for all paths; weight function constructed.
Test registered at 77441b4: three different sides beyond the cone of Theorem Y, 24 of 24 passed; error = .32-.55 times the probability of one path through the narrowest place.
This settles (as a candidate) the "if" part of the conjecture in unequal/PROOF.md.

### 12.119 Threshold for all shapes: where the margin is lost
unequal/THRESHOLD_ALL.md. Lemma 17: exactly at the threshold the inequality of Lemma 14 stays strict except along one segment [T,-T] through the centre, the route of a path through the neck. Lemma 18: the dressing determinant is >= 1-o(1) for all sides (loop of steepest ascent), no nearly-equal-sides assumption.
Not proved: CC, DD for all sides. Reduced to one construction: an approximate inverse that carries the critical waves in a tube around the segment.

### 12.120 Theorem GG: the threshold for all shapes (candidate proof)
unequal/THRESHOLD_PROOF.md. The critical waves are exact solutions on the whole lattice; they are dropped on one curve Gamma near the end of the critical segment [T,-T]. The error is E_s+UV with VU = M_L (pairing identity on a shifted line, checked to 1e-12), and 1+M_L is invertible by Lemma 18. Gives the inverse matrix and the joint law for any three sides and for any two gas points on the two sides of the segment, F(th) >= -C log N.
Weak points listed in section 5, first of all the elements near the ends T, -T.

### 12.121 The ends of the critical segment
unequal/ENDS.md. Normal form of the critical values at T, -T with explicit margins (Lemma 19). Two cases: tangency (generic) and cusp (two equal sides, by symmetry). CORRECTION: THRESHOLD_PROOF.md had claimed tangency for all shapes. The construction works in both cases; margin w0^3/(6q^2) resp. w0^2/(2|k|) on the dropping line.
Checked numerically on 5 marginal shapes.

### 12.122 Matching: threshold law -> two-gas law (Theorem HH, candidate, two equal sides)
unequal/MATCHING.md. W_j is a Coulomb gas of j particles on the loop; its equilibrium measure is the curve of Theorem Z (cut from c0 to conj c0, zero chemical potential = vanishing integrals over the ovals). One-cut expansion (Borot-Guionnet-Kozlowski) gives a Gaussian in j with centre 2H-l2 and curvature q/2, i.e. the two-gas law.
Checked with 600 digits: centre error halves, curvature error falls by 4 when the size doubles.
So in the window -eps N <= F(th) <= -eps' N the two-gas law has a second derivation, independent of the genus 2 kernel.

### 12.123 Hypotheses for the matching checked
unequal/MATCHING_HYP.md. All hypotheses of Borot-Guionnet-Kozlowski hold for W_j (two equal sides); the pair interaction is the Dirichlet Green function of a strip, with Fourier coefficients (pi/tau)tanh(K/2)/K > 0. Predicted term -(1/12)log N confirmed to 1e-4. The regime j*/N -> 0 is included after rescaling (limit: unitary ensemble); error O(1/j*).
Taken for granted: uniformity of the expansion in a compact family of interactions.

### 12.124 Matching for unequal sides (Theorem II, candidate, sketch level); a correction
unequal/RH_MATCHING.md. Steepest descent for the jump problem of the dressed kernel. Needs one leg of the zero set of F from c0 to the inner oval: true iff F changes sign on O_1 (Lemma 22, type A; 80 of 80 random cases). Then S* tends to the genus 2 kernel and the threshold law to the two-gas law; extends Theorem GG to a linear window.
Numbers for unequal sides: centre error O(1/N), curvature error O(1/N^2).
CORRECTION: the threshold theorem does not cover "every shape": shapes whose two smaller half-widths are equal have a degenerate critical point at the threshold (two necks open together). They need a separate treatment.

### 12.125 The exceptional shapes: tacnode, F_2 and Painleve II
unequal/TACNODE.md. Two equal smaller half-widths: at the threshold the gas region is pinched at one point and two liquid regions touch. Two loops, weights W_{j1 j2}. Scaling limits: balanced sector F_2(xi), one unpaired path h q(xi) F_2(xi), h ~ N^{-1/3} (checked, error N^{-2/3}, no free constant). So the one-gas law survives this threshold with error N^{-1/3}.
Two-loop law for the two heights: registered at 42cfc6e, 7 of 7 shapes passed (5.5 to 80 times better than the one-gas law). Not proved.

### 12.126 Literature comparison for the threshold work
unequal/LITERATURE.md. IMPORTANT: van Horssen-Kuijlaars (arXiv:2611.24278, section 3.5) describe the two transitions from one to two gas regions (hexagons N x BN x BN) and announce work on them. Our generic threshold with two equal sides is their B_crit,1, our tacnode shapes are their B_crit,2. The question is theirs; the laws are not in their paper.
The tacnode limit functions are known: Liechty-Wang (winding number on a circle, same trichotomy), Buckingham-Liechty (k-tacnode, nearly equal half-widths). Their second function checked in our model.
Nearly equal half-widths (f_0 != 0): same functions, tested separately (ktacnode2.out), sector 2/sector 1 within 2.7% at N=200. Numerical only.

### 12.127 Equation (100) of Berggren-Nicoletti for the hexagon; list of requests
ANSWERS.md: Professor Nicoletti's requests one by one with status. unequal/bn45.md: (100) checked for hexagons, log Z_{N,d} = A_N - (2 pi/tau)(d+t)^2, no 1/N corrections; e_0 = -t. First registered test 7 of 12 (one side named wrongly, sizes too small), second 8 of 8.

### 12.128 GPU sampler
code/gpu_shuffle.py, code/GPU.md: bit-parallel domino shuffling for periodic weights, one source for CPU and GPU. Checked on CPU (enumeration, Kasteleyn, facet law), compiled for CUDA, not run on a GPU.

### 12.129 Equation (100) for d proportional to N; correction of 12.127
unequal/macro.md. The test of 12.127 was circular for even sides. New test without reference (window average, 300 bit determinants): log Z_{N,d} = A_N-(2 pi/tau)(d+s(t))^2 also for d proportional to N, d in Z-l_1/2+t-s(t), s(t)=tau sum (-1)^{n+1} sin(6 pi n t)/sinh(3 pi n tau). Three registered tests failed, the fourth passed 6 of 6.

### 12.130 Equation (100) for the Aztec diamond with d proportional to n; derivation of the offset
unequal/aztec_macro.md. log Z_{n,d} = A_n-(pi/b)(d+s(t))^2, registered test 5 of 5 (one marginal). For the two-periodic weights F_1=0 and F_2 exactly quadratic. Offset of the gas height = (b/2 pi) average of (log theta)', derived from the degenerate Fay identity.

### 12.131 Theorem JJ: F_2 is exactly quadratic (candidate proof)
unequal/QUADRATIC.md. Aztec diamond, any genus: F_2(d') = F_2(0)-pi d'.(Im B)^{-1}d' near 0, with the limit shapes conditioned on the gas heights given by omega + holomorphic differential. Explicit range in genus 1. Order N^2 only.

### 12.132 Theorem JJ: hostile read, literature, genus 2
QUADRATIC.md: error corrected (quasi-frozen regions: middle zero); method credited to Bobenko-Bobenko 2407.19462, related term in Kuchumov 2603.21255. genus2_macro.md: first test failed (box lifted off the gas), second met two of three requirements: off-diagonal entry of Im B .1956 against .1968 at n=132.

### 12.133 Theorem KK: windows
unequal/WINDOW.md. F_2 is exactly quadratic also if the gas heights are prescribed only on windows W_i in the gas regions (small delta). Key: the smaller of the two maxima of the action on the oval is a strict H-Lipschitz extension of the dual potential. Candidate proof, Aztec diamond, any genus.

### 12.134 Theorem KK for the hexagon
unequal/WINDOW.md, sections 5, 6: hexagons with one gas region, all shapes under (S), windows and averages. Uses Lemma 14 and A1. Check: windowH.py.

### 12.135 Shuffling argument for all orders of (100)
unequal/SHUFFLE.md. Theorem LL (conditional): the label of the gas heights is conserved by a shuffling step up to e^{-cn}, hence its law is the discrete Gaussian with exponentially small error, for k = O(sqrt n) under hypothesis (G), for k = O(n) under (H). Tests: first unsuitable, second failed as registered (good at b=.3, undecided at b=.4).

### 12.136 Hypothesis (G) removed
unequal/LABEL.md. The label is defined by averages over faces that the shuffling step does not change; neutral pulls are local (Lemmas 25, 26), the average is near an integer (Prop. 27). Result: the law of the gas height label is the discrete Gaussian up to a relative error e^{-cn} for |k| <= c sqrt n (torsion weights). Candidate proof. (H) is reduced to decay of the tilted inverse matrix.

### 12.137 Hostile read of LABEL.md
Exact check of the shuffling step (1e-14). Lemma 25: gap closed (variances). Lemma 26 / Prop. 27: wrong for clustered charges, repaired with cells; Lemma 28 (polymer expansion) for test functions with signs. Remaining quoted inputs: decay of K^{-1} in the gas region, tree bound for cumulants.

### 12.138 Theorem MM: heights proportional to n, two-periodic weights
unequal/TILT.md. On the loops of Theorem G the real part is constant, so a pull l = lam n only shifts the levels; the end of the cut is spread over a window. Tilted decay (Lemma 29), tilted LABEL.md, one-step estimate relative to the Gaussian weight. Result: P_n(k) = discrete Gaussian * (1+O(e^{-cn})) for |k| <= delta_0 n. Candidate proof, first version.

### 12.139 Hostile read of TILT.md; translation of the weights derived
TILT.md: signs of the action along the axis and torsion checked (tilt_check.out), two imprecise places corrected, statement unchanged. TRANSLATION.md: the shift moves by the discrete Abel map, short derivation.

### 12.140 Two manuscripts written (paper2/, untracked)
paper2/gasfree.tex (9 pages): Theorems JJ, KK and the hexagon version, with the numerics. paper2/shuffling.tex (7 pages): Theorem LL/MM for the two-periodic weights, inputs (D), (L) and Theorem G quoted. Numbers in both checked against the output files; four overstatements corrected (delta_c against 2b/sinh, the negative slack, the odd part, the genus 2 factor). NOT to be sent out while the AI statement's last sentence is untrue.

### 12.141 Gaps in the two manuscripts
shuffling.tex: tree bound for cumulants removed (simpler proof with discs, see LABEL.md); torsion proved; a hole in the tilted part (generating function) found and closed by conservation of E e^{l label}; wrong reference corrected. gasfree.tex: the passage from the functional to partition functions proved from the local variational principle by compactness; Lemma 14 and its strict form for the hexagon included, no reference to unpublished files. Numbers corrected (16 tilts, not 24; factors in the shuffling test).
Inputs left: decay of the inverse matrix in the gas region (Berggren-Borodin), local variational principle for periodic weights, section 8 of dents.tex.

### 12.142 Second hostile read of shuffling.tex
(1) Theorem 1.2 of Berggren-Nicoletti fixes the law of the label only up to an integer: gap, closed by continuity in t and the rotation by 90 degrees at t=0 (check: unequal/integer_shift.out). (2) Disc estimate: local configurations of zero gas probability treated separately. (3) The decay of the kernel is now derived from published statements: Berggren-Nicoletti, Lemmas 5.1 and 5.3 (read), and Kenyon-Okounkov-Sheffield, section 4.5 (cited after Berggren-Nicoletti, not read).

### 12.143 Second hostile read of gasfree.tex: an error in the window proof
The strict inequality for curves in the closed gas region (WINDOW.md, Lemma 24) is false along the boundary; the compactness argument for chords was wrong. New proof without compactness of chords, see WINDOW.md (top) and paper2/gasfree.tex, section 4. Theorem KK unchanged. Checks: unequal/edge_equality.out.

### 12.144 Shuffling paper made self-contained; an error in the twisted formula found
* Closed form of the twisted parametrix: P_l = (1 or e^l) G + double loop integral, for all pairs of vertices; exact error on the axis. crossing/sec8_split.out: deviations below 1e-12.
* **Error found:** for u right, w lower the indicator term must carry e^l and the column must be divided by e^l when w is strictly right of the axis. Without this P_l is still an inverse off the axis but contains a growing term, so the decay argument (TILT.md, section 2) fails for those columns. The old test (K_l P - 1) cannot see it. crossing/sec8.py has the old normalization. In the axis columns, which Theorem G uses, nothing changes.
* **Gap found:** TILT.md section 4 used decay between the window and the boundary under the tilt, which was not proved. Replaced: means of height differences are computed with the full plane kernel Q only.
* Lemma "tiltdecay" sharpened: K_l^{-1} = Q + O(e^{-c n}) in the window. Registered test unequal/tilt_local.out: 6 of 6 passed; decay rates .66 (b=.3) and .21 (b=.5) per unit against 2M = .63, .17.
* The paper now relies on: the double contour formula (Boutillier-de Tiliere), Fay's identity for urban renewal, Theorem 1.2 of Berggren-Nicoletti. No longer on the dents manuscript, BN Lemmas 5.1 and 5.3 or KOS.

### 12.145 Third read of the shuffling paper: Theorem 1.2 was quoted beyond its statement
* **Gap:** Theorem 1.2 of Berggren-Nicoletti is for sizes k*l*N, here n = 0 mod 4. The paper used it for all n. Repair: exact one-step rule for the weights, w(m,t) -> w(m-1,t) for m even, w(m-1,t+1/2) for m odd (t = value at the central face), k+t conserved; so every class is joined to n = 0 mod 4 by at most three steps. Check: unequal/one_step.out (< 2e-14; other shifts of order 1). The first version of this check could not separate t from t+1/2 (it allowed inverse invariants); corrected before use.
* **Convention:** t at the central face refers to theta_4. With theta_3 it is t+1/2. Not said in the paper; now defined. Kernel: z = -t (n = 1,2 mod 4), 1/2-t (n = 0,3). unequal/z_check.out.
* Hypotheses of Theorem 1.2 checked in the source: only the genus of the curve; coinciding angles allowed. Its height (mesoscopic average) and S_F differ by o(1) in L^2 by the variance bound.
* gasfree.tex does not use Theorem 1.2 in its proofs.

### 12.146 Both manuscripts rewritten; shorter proofs
* **Window theorem (replaces the chord arguments of WINDOW.md and 12.143).** In the facet let m = larger minimum, M = smaller maximum of the action on the inner oval. m < M inside, m = M = boundary value, gradients on the boundary of the hole K. So E0 = (m+M)/2 is a stream function with gradient strictly inside K. For a small force lam add lam*(Newton field of the uniform density on the window) and glue near the boundary. Covers prescribed averages directly, windows = compact sets of positive area. Check unequal/stream_check.out: ratio at most .997 for E0 and 1.000 for m alone (the first version of the test used segments that left the gas region).
* **Hexagon:** same proof under condition (O): every minimum value is below every maximum value in the gas region. NOT PROVED in general; true at the centre under (S); holds at all grid points in 10 examples (unequal/hex_order.out). The earlier longer argument (12.143) did not need (O), so the hexagon window theorem is now stated with one more hypothesis. The theorem for the whole facet does not need (O).
* **Shuffling:** one tilted measure from the start; variance bound in a few lines (join f to the left and g to the right side of a larger box by paths that avoid each other); generating functions of the two labels compared directly. The free integer: one for each class of n mod 4.

### 12.147 Hostile read of the rewritten papers; condition (O)
* shuffling.tex: line by line, no error found. gasfree.tex: one imprecise definition (primitives of a and c must be log|z|, log|w|), corrected; no error in the proofs found.
* (O) (hexagon: every minimum value below every maximum value in the gas region): random search, 1414 hexagons with (S), 3.06e6 gas points, no failure (unequal/hex_order2.out).
* Attempts to prove (O), not successful. What is known if it fails at x: there are a maximum a and a non-adjacent minimum b' with V(a) < V(b'); for levels between them {F_x < kappa} is one arc of length different from 1; if the length is < 1, then F < 0 on this arc, so three critical points of F_x (two minima and a) lie between two consecutive zeros of F. It would be enough to exclude this. Counting zeros (at most 6 for every F' + <x,l'> + lambda), level curves in the annulus, and u -> u+1 do not suffice in the form tried.

### 12.148 Final check against the emails
All requests compared with the wording of the emails: ANSWERS.md. Not done: hexagons with several angles per family (constant), general macroscopic polygons, a run on a GPU. New end-to-end check of the theorem in all four classes of n mod 4 (unequal/final_check.out): mean of the averaged height right to 2e-8 for n = 28..31, t = .1, .25. The formula for the shift of the hexagon is now stated as a conjecture in the free energy manuscript. Notation cleaned (omega for the one form, no double use of G, N, E).

### 12.149 Condition (O): another attempt, not successful
* Reformulation: (O) at x holds iff some level set of F_x on O has six points (then all maxima lie above and all minima below that level). It can only fail for a maximum and the minimum opposite to it.
* Ingredients: F_x(u)-F_x(u+1)=2F(u) has six simple zeros (S); F_x(u)+F_x(u+1)=2<x,l(u)> has exactly one maximum and one minimum per period, since l runs once round the strictly convex boundary of K. The second fact was not used before.
* Tested two natural candidates for the separating level (unequal/o_level.py): the mean of F_x over O, and the mean of F_x at the six zeros of F. Both fail at 30-90% of the gas points, so neither gives a proof. A separating level exists at every tested point, but it is not one of these.
* Status unchanged: (O) is tested at about 3e6 points and not proved.

### 12.150 Condition (O): reduction to one configuration (continuity argument)
* (O) holds at x=0 and G is connected, so if it fails somewhere there is a first failure along a path from 0: a point x in G where a maximum a and the minimum b opposite to it have the same value kappa, while all other pairs are still strictly ordered.
* At such x the order on O is a, c2, p, c3, b, c5, q, c6 (c2, c6 minima < kappa; c3, c5 maxima > kappa; p, q the transversal crossings of the level kappa). So {F_x <= kappa} is one arc J (through a, from q to p) of length L, and {F_x >= kappa} is its complement.
* Case L < 1: for u in J, u+1 is not in J, so F(u) = (F_x(u)-F_x(u+1))/2 <= 0 on J, with equality only at level points. The zeros of F are simple (S), so F < 0 inside J and F > 0 inside J+1. All six zeros of F then lie in the two gaps between J and J+1, three in each, and on both gaps F_x >= kappa at u and at u+1. Case L > 1 is the mirror image (complement shorter than 1). L = 1: then b = a+1 or p = q+1, and a level set with four points would contain all zeros, impossible as before.
* Missing: a contradiction in the case L < 1. This needs the second fact (F_x(u)+F_x(u+1) has one maximum and one minimum per period) on the gaps. Not found.
* (12.150, continued.) In the case L < 1, order on O: p, g1, q+1, J+1, p+1, g2, q, with g2 = g1+1. F(p) <= 0 <= F(q+1), so on g1 the sign of F is -,+,-,+ with three simple zeros z1<z2<z3, at which F_x(z)=F_x(z+1). On the complement of J the function F_x has exactly four monotone pieces (up to c3, down to b, up to c5, down to q). A contradiction needs: the graphs of F_x on g1 and of F_x(.+1) on g1 cannot cross three times. Monotonicity alone does not exclude this; it needs the one-max-one-min property of F_x(u)+F_x(u+1). Not closed. Recommendation: stop here; (O) stays an assumption.

### 12.151 Condition (O) is no longer needed
The hexagon window theorem now uses the McShane-type extension E0(z) = min over boundary points y of (E(y) + d_eta(y,z)), with d_eta the path metric of the support function of K, lowered by eta on a compact set C. E0 = E on the boundary needs the chord inequality (Lemma hexchord, the old Lemma hexlemma, proved without (O)); strictness inside C needs a gain (Lemma hexgain, the old gain argument). So Theorem 1.3 is now stated without (O). (O) itself is still open, but nothing depends on it.
Delicate point closed (same day): take kappa(p) = midpoint of V_a, V_b' and L(p) = length of {F_p < kappa(p)}; L is continuous (level sets have measure zero), never 1 (six zeros of F), so L-1 has constant sign along the path; ends give the contradiction.
* CORRECTION to 12.151 (same evening): the step with lambda != 0 near the boundary of the facet still uses (m+M)/2, which needs (O) near the boundary (the gluing needs strictness of the near-boundary function, a boundary-valued gradient does not suffice since the error term D grad(chi) does not scale with chi). So Theorem 1.3 (windows) now assumes (O) only in a neighbourhood of the boundary. The McShane construction removes it in the interior. Still open.
* (12.151, final.) (O) is not needed near the boundary either: use the merging cluster only. Non-cusp: half the sum of the merging max and min. Cusp with minima c1, c3 and maximum c2: (V_c2 + max(V_c1, V_c3))/2; on the arc where c1, c2 merge, V_c3 < V_c2 = V_c1 since c3 is a neighbour of c2. Gradient = midpoint of two different points of the boundary of K. So Theorem 1.3 (windows) holds under (S) alone. (O) is open and unused.

### 12.152 Condition (O) reduces to the boundary of G
Delta = V_a - V_b (max a, opposite min b). At an interior minimum of Delta: grad Delta = l(theta_a) - l(theta_b) = 0, so theta_b = theta_a + 1 (l injective mod 1). Then F'(theta_a) = 0 and F''(theta_a) <= 0, so theta_a is a local maximum of F with F(theta_a) = Delta/2 < 0, contradicting (S) (maxima of F positive). So (O) on G follows from Delta >= 0 on the boundary. On the boundary only two inequalities are not automatic: g below the surviving maximum and above the surviving minimum that are not next to the merged point (12.150 numbering: the pairs a0-b1, a2-b0). Not proved. Written as a remark in the free energy manuscript.

### 12.153 (O) reduces to the six cusps
* Non-cusp boundary point where theta_a (or theta_b) merges: at a boundary minimum of Delta, grad Delta = l(theta_a)-l(theta_b) is normal to the boundary, and the normal is parallel to l'(theta) (differentiate <x,l'>=-F', <x,l''>=-F''). A chord of the strictly convex boundary of K parallel to the tangent at its end is impossible; the zero chord is excluded by the interior argument (also with the signs: degenerate theta_a gives F''(theta_a) <= 0 or >= 0 as needed, value of the wrong sign).
* Boundary points where neither merges: Delta > 0 automatically.
* Cusps (unit/cusp_sign.py): six cusps, types max-min-max and min-max-min alternate. At a cusp the minimum condition only gives <grad Delta, w> >= 0 (w into G). Numerically <l(theta_c)-l(theta'), w> has one sign for all theta', and this excludes the two outer members of the triple, not the middle one. Remaining claim: at a min-max-min cusp the degenerate minimum is not lower than the other minimum (and symmetrically). Not proved.
* (12.153, continued) Cusp inequality checked numerically (unequal/cusp_val.py): tau = .3, .5, .8 and three shapes, all 42 cusps: degenerate extremum minus the other one of the same type is between .31 and 3.7, never close to 0. The other extremum is at distance .55-.64 from theta_c (not 1, so the u -> u+1 trick does not apply directly). Assuming the inequality fails gives again the one-short-arc configuration of 12.150 (L<1, F<0 on the sublevel arc); not excluded. Stopping here.
* (12.153, continued) Further attempts at the cusp inequality, none successful:
  - Equality case g = V_b (two equal global minima at a min-max-min cusp): F_x(u) - F_x(u+1) = 2F(u) gives only -G(u+1)/2 <= F(u) <= G(u)/2 with G = F_x - min >= 0, and F <= 0 at both minima; no contradiction (an earlier quick argument that F(theta_c) = 0 was wrong: it used u+1 and u-1 as different points).
  - Symmetry F_{-x}(u+1) = -F_x(u): G = -G and the two cusp types are exchanged; no new information.
  - Regular hexagon: cusp gap / (2 max F) = 1.20, 1.41, 1.68 for tau = .3, .5, .8; no identity.
  - What would work: since the interior and the smooth boundary are excluded for every model, (O) can only change in a family of models through equality at a cusp. A computer-assisted proof (interval arithmetic for the six cusps, over the parameter set of the class) would settle it; the margins (.31-3.7) are large. Not done.
* (12.153, continued) Regular hexagon, tau from .8 to 2.3 (unequal/cusp_tau.py): cusp gap / (2 max F) = 1.68, 1.80, 1.87, 1.91, 1.93, 1.94, 1.95, 1.95, tending to 2. So in the weak-gas limit tau -> infinity, gap ~ 4 max F. There F is close to its first Fourier mode (A sin 3 pi u type) and l is close to an ellipse, so the limit should be computable by hand. Plan for the regular hexagon: perturbative proof for large tau, rigorous (interval) computation on a compact tau range. Not done.
* (12.153) Weak-gas limit computed: regular hexagon, first Fourier modes of F cancel (sum of s_k e^{-i pi p_k} = 0), leading F ~ A sin 3 pi u (size e^{-3 pi tau/2}), l ~ first mode of size e^{-pi tau}. Limit model f = sin 3 pi u + x.(cos 2 pi u, sin 2 pi u): cusps at |x| = 9/4, degenerate value 5/4 at u = 1/2 for x = (-9/4, 0), other min -85/32, gap exactly 125/32 (= 3.90625, matches the ratio 1.953 = 125/64 seen numerically). So (O) holds for the regular hexagon for large tau (perturbation; written as part of the remark). Open: moderate tau, and other shapes.
* (12.153) Unequal sides, large tau: the first Fourier mode of F (amplitude |sum s_k a_k e^{-i pi p_k}| e^{-pi tau/2}) dominates sin 3 pi u (e^{-3 pi tau/2}) unless the sides are equal up to O(e^{-pi tau}). So for large tau (S) forces near-regular shapes, and the limit model is f = sin 3pi u + e cos pi(u-u0) + x.(cos 2pi u, sin 2pi u). unequal/trig2.py: (S) holds up to e about 1.15 (u0=0) to 2.95 (u0=1/6); cusp gap >= 2.0 on the whole (S) set sampled (3.9 at e=0, 2.0 at the far edge u0=1/6, e=2.95). So in the weak-gas regime (O) reduces to a two-parameter explicit trigonometric inequality with gap >= 2. Rigorous check not done.

### 12.154 Condition (O) is FALSE in general; two errors corrected
* ERROR 1: cusp_val.py, cusp_tau.py and the first limit computation classified the degenerate extremum by the type of the nearest grid critical point. That is wrong at a cusp (the degenerate point is flat). With the type from the sign of the fourth derivative: regular limit model, cusp x = (-9/4,0): degenerate MAXIMUM 5/4 at u = 1/2, other maximum 13/4 at u = 3/2, gap 2 (not 125/32). The numbers in cusp_val.out / cusp_tau.out are not the cusp gaps.
* ERROR 2 in the search: limit_cusps.c first excluded points near the antipode instead of near the cusp. Fixed.
* Corrected limit computation (unequal/limit_cusps.c): gap becomes negative near the end of (S): -0.165 at e = 2.99, u0 = 1/6. Direct check of (O) in the limit model (unequal/limit_O.py): fails at 142 of 3124 gas points for e = 2.9, u0 = 1/6, at 314 of 2878 for e = 2.99; holds for e = 0, (2, 1/6), (1.1, 0).
* Real hexagon: tau = 1, a = (1, .887, .887) (two equal sides, close to the end of (S), three zeros of F close together): (O) fails at about 20 of 250 grid points, worst margin -2e-3 at N=1200, -8.6e-5 at N=6000 (small, close to the boundary of G). The limit model failure is robust; the finite one is small but consistent with it.
* The random search of 12.147 (tau <= .92) did not reach this regime. (O) is not used in either paper (12.151). The remark in the free energy manuscript now says that (O) is false in general.
* (12.154) Consistency check of the window proof where (O) fails (unequal/limit_chord.py, limit model, K = unit disc): chord inequality g(y)-g(x) <= |y-x| for straight chords inside G holds with max excess -6e-7 (rounding) at e = 0 (93172 chords), e = 2.9 (12832), e = 2.99 (6110), u0 = 1/6. So Lemma hexchord and the McShane construction are consistent exactly where (O) fails.

### 12.155 New idea: a shuffling proof for the hexagon (Conjecture 7.1 of the free energy manuscript)
Idea: replace domino shuffling by sliding one train track across the hexagon with Yang-Baxter (star-triangle) moves. For Fock weights these moves keep the Fock form and shift t at the moved faces (BCdT). Each local move changes heights only near the current position of the track, so the facet height read from a window away from the track is preserved; switching between two windows costs the probability that they disagree, which is exponentially small (as in the shuffling manuscript). Then Theorems H/FF at the far end would give the exact discrete Gaussian with e_0 = -t for heights up to delta_0 N. Not built: (1) a sequence of moves from the hexagon (A,B,C) to (A+1,B,C) or similar; (2) periodicity of t along the chain; (3) the tilted parametrix for the hexagon.
Registered tests of the predicted mechanism (fixed window, half side 3, regular hexagon, tau=.5, t=.1):
* hexfix.out, l = +-1, +-2, +-4: |R_{N+2}-R_N| from 2.5e-6 (N=12) to below 1e-12 (N=32), factor about 5.3 per step of 2. PASS.
* hexfix2.out, l = +-10, +-20, +-30 (mean label shifts up to about 1.2): l=10: 2.3e-6 -> 4.6e-13; l=20: 7.7e-5 -> 2.6e-11; l=30: 4.5e-3 -> 4.1e-10 (N=16 -> 36). PASS. Same rate for all l, as the shuffling mechanism predicts.
* (12.155) Search for a direct coupling between hexagons (unequal/hexgrow.py, hexgrow2.py; exact, (3,3,3) against (4,3,3), (3,4,3), (4,4,3), (4,4,4), (3,3,4), t' = t + k/6 and a continuous scan of t', translations up to 2): edge probabilities never agree; mean height differences agree at most at 11 of 36 faces to 2e-3 (accidental). So there is no one-step coupling between hexagons of the class that keeps the heights at a large set of faces, as domino shuffling does. This does not exclude a sweep of local moves through non-hexagonal intermediate domains (a sweep touches every face, so the end-to-end comparison is not expected to match). Route 1 stays open; it needs an explicit construction.
* (12.155) Route 1 is impossible inside the class, for a structural reason. In train-track language a shuffling step swaps two adjacent parallel tracks; this is a nontrivial local move (urban renewal along a strip) only if the two tracks have DIFFERENT angles. In the Aztec diamond the families carry 0, 1/2 and 1/4, 3/4, so swaps are nontrivial; that is the mechanism of domino shuffling. In the hexagon class every family has ONE angle (1/6, 1/2, 5/6), so swapping parallel tracks of one family is the identity, and adding a track at the boundary does not give the bigger hexagon (the bigger hexagon's boundary strip is not frozen). This explains the negative result of hexgrow*.py. A growth would have to pass through weights with two angles in a family, i.e. outside the class (and into the generic-angle territory that is not being worked on). So for the hexagon of this class, Conjecture 7.1 stays numerical. Route 2 needs an exact formula for tilts proportional to N, which is new.

### 12.156 Idea for Conjecture 7.1 without growth: chain the local law through tilted models
* Key identity: T_l(v) = e^{b l^2/4pi} e^{-lv} T_0(v - bl/2pi) (hexagon: tau in place of b). So the kernel of the tilted model is the untilted Fock kernel with the shift parameter moved by a REAL amount, times the gauge factor e^{-l(eta-zeta)} that the parametrix already handles. A tilted model is "the same model at another shift", locally.
* Plan: d/dl log E e^{l X} = E^{(l)} X. Compute E^{(l)} X by Theorem H's telescoping (small extra cut tilt l' on top of the base tilt l), which gives d_l log T_l(z) + c up to e^{-kappa N}. Integrate from 0 to lambda N.
* Obstacle (not solved): the base tilt must be by a window average S_F (so that the field is smooth and the tilted kernel decays), while the telescoping computes the tilted mean of h(f0) along a cut. The difference E^{(l)}[S_F - h(f0)] is a local neutral quantity that changes with l by O(1/N) per unit of l (Lemma "means"); integrated up to lambda N it gives an O(1) error in the log generating function, not an exponentially small one. A tilt by h(f0) alone has no smooth field (curvature at one face) and the local noise is wildly tilted. Needed: an exact formula for that neutral correction, or a tilt that is both smooth and exactly telescopable.
* (12.156, continued) WAY AROUND THE OBSTACLE: do not integrate in l; compare neighbouring heights at their own tilt.
  For a target height k choose l = l(k) with the tilted centre near k. With P^{(l)} the measure tilted by e^{l S_F}:
    P(k+1)/P(k) = e^{-l} * [P^{(l)}(k+1)/P^{(l)}(k)] * [E(e^{l(S_F-label)} | label=k) / E(e^{l(S_F-label)} | label=k+1)].
  (A) Local law of the tilted model: P^{(l)}(k+1)/P^{(l)}(k) for k within O(1) of the tilted centre is the discrete Gaussian ratio with the shift parameter moved by the real amount bl/2pi (identity for T_l), up to e^{-cN}. This is Theorem H / Lemma int for the tilted model; it needs a parametrix with the smooth window field plus a SMALL cut tilt on top (cross terms (e^{l'}-1)G are then small, as in Theorem H).
  (B) Conditional noise: the law of S_F - label given label = k does not depend on k, up to e^{-cN}, in the tilted measure. The noise has size O(1/N), so l(S_F - label) = O(1); (B) is a statement about mixing in the window.
  Then completing the square cancels the tilt exactly: P(k+1)/P(k) = exp(-(pi/b)[(k+1+t)^2-(k+t)^2]) (1+O(e^{-cN})) for |k| <= delta_0 N, and the product over k gives Conjecture 7.1 (hexagon) / the shuffling theorem (Aztec) without any growth step. No integration in l, so the O(1/N) drift of 12.156 never enters.
  Status: plan only. (A) and (B) not proved; (B) is the new ingredient.
* (12.156) Test of (B), registered (unequal/condB.py, condB.out): twist by e^{i theta h(f*)}, f* a facet face at distance round(N/4) from a window of half side 2, theta = 1,2,3. Max change of the window edge probabilities: N=10: 1.0; 14 and 18 (same distance 4): 2.0e-3; 22 and 26 (distance 6): 2.8e-5. PASS (factor 3.6e4). The change depends only on the distance between f* and the window and decays exponentially in it (factor about 8.5 per unit of distance), as (B) predicts: the local configuration does not see the facet height.
* (12.156) Hexagon tilted kernel, step 1 of RATIO.md (A). Test 1 (unequal/hextilt.out; window m = N/4, l = lam N): FAILED as registered, factor 4.8 only; reason: the field then depends on N, so N -> N+4 measures the O(1/N) response to the field, not the parametrix error (the claim is K_l^{-1} = Q_N + O(e^{-cN}) with an N-dependent Q_N). Test 2 (hextilt2.out; same field at all N, m = 6, l = 6 and 12): central edge probabilities change by 3.5e-7 -> 8.2e-13 and 7.5e-7 -> 2.4e-12 from N=16 to 32, factors 4e5 and 3e5, rate about e^{-0.8 per unit of N}. PASS. A direct test of the N-dependent statement needs Q_N (a much larger domain with the same field); not done.
* (12.156) The N-dependent statement directly (unequal/hextilt3.out): window m = N/4, l = lam N, the same field on the hexagon of size N and of size 3N/2. Central edge probabilities differ by lam=.25: 1.1e-5, 3.2e-7, 1.0e-8, 5.3e-10; lam=.5: 9.4e-6, 3.3e-7, 2.0e-8, 1.4e-9 (N=12,16,20,24). PASS (factors 2e4, 7e3). So K_l^{-1} = Q_N + O(e^{-cN}) holds for tilts proportional to N, as step 1 of (A) needs.
* (12.156) Steps 2-3 of (A) end to end (unequal/hexA.out): base window tilt l = N/4 (m = N/4), extra cut twist l' = +-.5, +-1 at the centre. After removing the discrete Gaussian part LG(l+l') - LG(l), the remainder (local term, about 5e-3 to 1.5e-2) agrees between the hexagon of size N and of size 3N/2 with the same field: difference 7.7e-7, 4.9e-8, 2.4e-9, 1.7e-10 for N = 12, 16, 20, 24. PASS (factor 4.6e3). The two sizes have different lattices of labels (Z - N/2), so the discrete Gaussian part is not cancelled trivially. So with a base tilt proportional to N the label law near the tilted centre is the discrete Gaussian with the moved shift, up to e^{-cN}: (A) holds numerically. All pieces of the ratio method are now checked numerically; proofs not written.
* (12.156) WAY OUT (RATIO.md, Theorem GF): in generating-function form, log E e^{l S_F} = log T_l(z)/T_0(z) + A_N(l) + O(N e^{-cN}) for |l| <= lambda_0 N, A_N local (from the full-lattice field model) and O(1). This needs Lemma T and the telescoping of (A), but NOT window-size (B). It already gives (100) for the hexagon with F_2 exactly quadratic, F_1 exactly linear, e_0 = -t. Only the pointwise law P(k) needs window-size (B).
