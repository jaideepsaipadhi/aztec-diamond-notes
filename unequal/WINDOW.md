# Theorem KK: the energy is exactly quadratic also when the gas heights are prescribed only on small windows
**Later on 23 December: replaced by a much shorter proof without chords, NOTES 12.146.**
**ERROR FOUND (23 December, second hostile read); the proof below is replaced by section 4 of paper2/gasfree.tex.** Lemma 24 claims strict inequality for all curves in the *closed* gas region. False: along the boundary of the gas region the increment of g equals the H-length (edge_equality.out, 4e-7). So step 3 (compactness of far chords) fails for chords that hug the boundary.
 Repair, simpler: with two maxima and two minima on the oval every minimum lies below every maximum. If the pairs merging at x and y share a critical point, follow it. If not, take a maximum alpha at x, a minimum beta at y: g(y)-g(x) <= length + V_z(beta)-V_z(alpha) for any z on the chord, and this is negative away from the one arc where they merge; a chord near that arc would enclose the window. For averages a gain is needed only for chords that leave a collar, and there strictness is true. Hexagon: the same with the level set argument of Lemma 14. The theorem is unchanged.
Candidate proof, read only inside the project. It proves condition R of QUADRATIC.md for small tilts. Aztec diamond, any genus; notation of QUADRATIC.md. (Hexagon: section 5.)
**Theorem KK.** (Averages over windows: see step 4.) Let W_i in G_i(0), i=1..g, be compact and connected, with more than one point. There is eps > 0 such that for |delta| < eps the height function h_lam of Theorem JJ maximises E among all admissible h that agree with it **on W_1,...,W_g only**. So
   F_2(delta; W) = F_2(0) - pi delta^T (Im B)^{-1} delta   for |delta| < eps.
Necessary: |lam_i| <= Per(W_i), Per = perimeter of the convex hull in the gauge H_i below. So eps depends on W.

**Notation.** Hole K_i of the amoeba; H(v) = sup over p in K_i of p.v (after the rotation that makes p dual to grad h) = cost of a unit step of the gas surface, per length. For a curve, H-length = int H(normal). On the oval A_i: V_z(q) = Re int^q (omega_lam - x a - y c), z=(x,y); dV_z(q)/dz in direction e is p(q).e', p(q) in the boundary of K_i, so |change| <= H.
 In G_i the function V_z has two maxima and two minima; on the boundary of G_i one maximum has merged with one minimum. g(z) = value of V_z at the merged point, for z on the boundary of G_i; its increments are the flux of p.

## Step 1: reduction to an inequality for sets
Let h be admissible, h=h_lam on the W_i, phi = h-h_lam. Outside the gas regions use the certificate p of Theorem JJ, inside sigma(s_i+v)-sigma(s_i) >= H(v). Then E(h)-E(h_lam) <= sum_i [ flux term over the boundary of G_i, int phi p.n - int_{G_i} H(grad phi) ]. By the coarea formula this is <= 0 if for every set A in G_i \ W_i
 (*) flux of p through (boundary of A) cap (boundary of G_i) <= H-perimeter of A inside G_i, and the same with the opposite sign.
 A component of A is bounded inside G_i by chords (curves in G_i between boundary points) and closed curves. Adding up, (*) follows from
 (*1) for a chord from x to y that cuts off a region not containing W_i: |g(y)-g(x)| along the arc of that region <= H-length of the chord;
 (*2) for a closed curve round W_i: |lam_i| <= its H-length. This holds if |lam_i| <= Per(W_i).
## Step 2: lam=0
**Lemma 24.** For lam=0 let M(z) be the smaller of the two maxima of V_z. Then M = g on the boundary of G_i, and M(y)-M(x) <= H-length of any curve in G_i from x to y, **strictly if x != y**. The same for the larger of the two minima.
*Proof.* At a boundary point V_z has on the circle A_i one maximum, one minimum and an inflection point between them, with value in between. Just inside G_i the inflection point splits into a maximum and a minimum; this maximum is the smaller one. So M=g there. Along a curve M is Lipschitz and its derivative, where it exists, is that of V_z at a fixed critical point, i.e. p(q).e' <= H(e').
 Equality requires that p(q(z)) supports K_i in the direction e' almost everywhere, and that the curve is as short as possible. H is strictly convex as a gauge because the boundary of K_i has no segments and no corners (oval of a Harnack curve), so the curve is a segment, e' constant, and q(z)=q constant. Then q is the merged point both at x and at y. But V'(q)=V''(q)=0 are two linear equations with one solution z. So x=y.
 The sign: -g is treated with the larger minimum. For lam=0 V_z is single valued, so both arcs give the same difference. QED
 (The function M is the extension to gas regions constructed in Bobenko-Bobenko 2407.19462, section 5.2, in another form; the strictness is what is needed here.)
## Step 3: small lam
**Far chords.** The pairs (x,y) with |x-y| >= r and curves of bounded length form a compact set. By Lemma 24 the slack is at least some s(r) > 0 for lam=0 (limits of chords lie in the closure of G_i, where the proof is the same). Boundary, g and H depend continuously on lam, the two arcs differ by lam_i: slack >= s(r)/2 for small lam.
**Near chords.** For |x-y| < r, r small, uniformly in small lam, x and y are close along the boundary, or on the two branches at a cusp. Follow critical points of V_z along the chord.
 (i) Away from cusps the pair that merges at x is the pair that merges at y, since the other two critical points stay apart. Following its maximum, V at the followed point is continuous, equal to g at both ends, and changes by at most the H-length.
 (ii) At a cusp three critical points are close, max-min-max or min-max-min. If x and y are on different branches, the middle one merges at x with one neighbour and at y with the other. Follow the middle one: the same conclusion.
 No periodicity of V_z is used, only a neighbourhood of the critical points. The region cut off by a near chord is the small one, which does not contain W_i.
So (*1) holds for small lam, (*2) for |lam_i| <= Per(W_i) > 0. QED

## Step 4: prescribed averages
**Corollary.** Let the W_i be closed boxes in G_i(0) and prescribe only the averages of h over the W_i, equal to those of h_lam. For small delta h_lam is again the maximiser, with the same energy.
*Proof.* Now phi has average 0 on W_i instead of phi=0. Add the term lam_i * average(phi) = 0 with the right sign: instead of the flux 0 one has the uniform source lam_i 1_W/|W|. By coarea it suffices that for every A in G_i
  |flux through (boundary of A) cap (boundary of G_i) - lam_i |A cap W_i|/|W_i| | <= H-perimeter of A inside G_i.
 *Closed curves* (components of A or of its complement, compactly inside, meeting W_i in area a): left side <= |lam_i| a/|W_i| and the perimeter is >= c sqrt(a) >= c a/|W_i|^{1/2}: true for |lam_i| <= c |W_i|^{1/2}. Closed curves whose exterior part counts (A = G_i minus a set B): left side |lam_i| |B cap W_i|/|W_i|, same bound.
 *Near chords* do not meet W_i and cut off a region without W_i: step 3. *Far chords* have slack s(r) at lam=0, and the new term is at most |lam_i|. QED
 This is the situation of macro.md and aztec_macro.md (tilt by l * average over a box); lam_r there is the bound from A containing the whole box.

## 5. The hexagon
**Theorem KK'.** Hexagon with half-widths N a, three different sides allowed, one angle per family, one gas region (condition (S) of ONEGAS_PROOF.md). Then the same holds for windows W in G(0), prescribed heights or averages: F_2(delta;W) = F_2(0) - (2 pi/tau) delta^2 for small |delta|.
*Proof.* Theorem JJ for the double cover, then steps 1-4 with these changes. The inner oval of the double cover has length 2 and V_z has three maxima and three minima in G; on the boundary one pair has merged. The action has no period for lam=0.
 Lemma 24 is replaced by Lemma 14 of ONEGAS_ALL.md (|g(y)-g(x)| <= H-length for paths in G) and A1 of ONEGAS_PROOF.md (strict for every path if x != y); both use (S). Near chords: the other four critical points stay apart from the merging pair, or from the three at a cusp; the argument did not use their number. QED
 (S) is needed: past the threshold there are two gas regions.
 Check (windowH.out, regular hexagon, tau=.3, .5, 3500 to 5600 chords): slack positive in all cases below the perimeter bound, smallest 2.6e-7 for neighbouring points; negative for tau=.5, rho=.1, delta=.04 and .06, above the bound .0183.
## 6. Hostile read
 * Both signs in (*1): the one with M (smaller maximum) for the path x to y, the other one with M for the reversed path; the larger minimum is not needed.
 * Cusps on the boundary at lam=0: at a max-min-max cusp both maxima have the value g; at a min-max-min cusp the middle maximum has it and is the smaller one. So M=g also there.
 * Far chords in step 3 need the *closed* gas region for the limit; Lemma 24 allows curves that touch the boundary, because M is defined and Lipschitz up to the boundary. For the hexagon A1 is stated for paths with interior in G; a limit path that touches the boundary is divided there into finitely or countably many such paths and pieces of the boundary. On pieces of the boundary the inequality holds with equality or better, so strictness needs one interior piece. A path that runs only along the boundary cuts off an empty region and is no chord. This point deserves a referee's attention.
 * What is proved is a statement about the functional E. The step to probabilities is the large deviation principle, quoted.

## Numerical check (windowR.py, genus 1, b=.3 and .5)
Slack of (*1) for all straight chords inside the gas region between 200 boundary points, window = box of half side rho: positive in all cases below the bound Per(W); smallest values 1e-7 to 1e-4, for neighbouring points. Negative (-.38, -.50) for b=.5, rho=.05 at delta=.03, .04, above the bound .0193.
 A first version of the check gave slack -.03 for delta=0: it had included chords that leave the gas region.
**For a referee.** Compactness of far chords when G_i has cusps; coarea formula with the boundary term; the identification of H with the subdifferential of sigma (Kenyon-Okounkov-Sheffield).
**Still open.** The order N (F_1) for heights proportional to N; an explicit eps.
