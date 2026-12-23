# Threshold results and the literature
Checked by search and by reading the relevant statements of three papers (23 December 2026). Not a complete survey.

## 1. van Horssen-Kuijlaars, arXiv:2611.24278 (18 Nov 2026) - ANNOUNCED OVERLAP
Regular hexagon, the same weights as here. Their section 3.5, "Outlook: transitions to two smooth phases", describes the problem treated in our threshold files, as work they intend to do:
 * hexagons N x BN x BN; one smooth region for B_crit,1 < B < B_crit,2, two outside; equilibrium measure on a cycle, a subarc (B > B_crit,2), or a cycle together with an arc (B < B_crit,1); genus 2 in the last two cases;
 * from simulations: for B -> B_crit,2 the two regions merge at a cusp point, for B -> B_crit,1 along a segment that joins two cusp points; "of a different nature"; they hope to report on it.
 Our results for these shapes:
 | their transition | sides | here |
 |---|---|---|
 | B_crit,1 | one long, two short equal sides | a_1=a_2 larger: generic threshold, critical segment [T,-T], cusps at its ends (THRESHOLD*.md, ENDS.md, MATCHING.md) |
 | B_crit,2 | one short, two long equal sides | two smaller half-widths equal: tacnode (TACNODE.md) |
 Both of their observations agree with what we find: the segment between two cusps, and the merging at a point. In our notation B_crit,1 = 1/(kappa(tau)-1) (Theorem Y); B_crit,2 = 15.9 at tau = .3 (a = (.53138,.53138,1)).
 *The priority for the question and for the description of the two transitions is theirs.* What they do not state: any law for the heights at or near the transition, three different sides, the critical segment as the place where the estimate is lost, the weights W_j, the Tracy-Widom/Painleve II limits. Whether they have these in preparation is unknown.
 This should have been written down when their paper was first used; it was not.
## 2. Liechty-Wang, Ann. Probab. 44 (2016), arXiv:1312.7390, and Buckingham-Liechty, "The k-tacnode process", arXiv:1709.07141
 Nonintersecting Brownian motions on a circle; the total winding number corresponds to our j = K_2-K_1.
 * Theorem 1.2 of Liechty-Wang: subcritical, winding number 0 up to an exponentially small probability; critical, probabilities of +-1 equal to const n^{-1/3} q(sigma), q the Hastings-McLeod function; supercritical, a discrete normal distribution. *This is the same trichotomy as at our exceptional shapes*: one gas / tacnode window / two gas regions.
 * Buckingham-Liechty: with a drift of order log n/n the winding number is k or k+-1, with Painleve II tau functions U_k, V_k. This is our case f_0 != 0 (nearly equal half-widths), listed as open in TACNODE.md, section 4.
 So the limit functions in TACNODE.md are **not new**: they are the known universal functions of this transition. New here would be the model (gas regions of a doubly periodic hexagon) and the finite-size two-loop law.
 **Transfer.** In our normalisation sector(k+1)/sector(k) -> h^{2k+1} e^{-2f_0} 4^k i U_k(xi), with i U_0 = q and 4 i U_1 = (q'^2-xi q^2-q^4)/q = (log F_2)'/q (Backlund step from their system (1.19)).
  *Check* (ktacnode.out): tau=.4, .6, .8, xi = 1, 0, -1, N = 50, 100, 200: sector 1/sector 0 between .956 and 1.019, at N=200 within 1.8%; sector 2/sector 1 between .843 and 1.028, at N=200 within 6.4%. The deviations shrink by a factor of about .6 per doubling (N^{-2/3}).
 The table above has f_0 = 0 only. *With f_0 != 0* (ktacnode2.out; tau=.6, .8; half-widths (b+d,b-d,1)N, d = c log N, c = +-.05, +-.15; xi = 0; |f_0| up to 2.5): sector +-1/sector 0 within 1% at N=50 and .3% at N=200; sector 2/sector 1 within 7.2% at N=50 and 2.7% at N=200. In one series sector 1 overtakes sector 0 (ratio .62, .95, 1.45), so the window where the dominant sector changes is covered.
 These are comparisons of the loop weights of our conjectured two-loop law with the known functions, made after the formulas were read: not blind, not a proof, and not a comparison with the exact hexagon.
## 3. Generic threshold
 weight(j) of pinch2.md is the "birth of a cut" weight of random matrix theory (Eynard; Claeys; Mo; Bertola-Lee), cited there from the start. Known mechanism; the application to heights of gas regions was not found in the search.
## 4. Tacnodes in tilings
 Adler, Johansson, van Moerbeke and others: tacnodes of liquid regions separated by *frozen* regions, non-convex domains. Charlier-Duits-Kuijlaars-Lenells (arXiv:1907.02460): a tacnode between two liquid regions of a periodic hexagon at the transition from low to high temperature, without a gas region.
 Not found: a tacnode through a gas region together with the law of the gas heights.
## 5. Berggren-Nicoletti, arXiv:2502.07241
 Discrete Gaussians for fixed smooth spectral data, Aztec diamond. Transitions are not treated in what I have read.
