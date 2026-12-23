# Threshold: order of reading and hostile read
Read by the author of the proofs, so this replaces no outside check.
**Statement (two equal sides).** a_1 = a_2, 0 < tau <= .95, Phi_1 = Phi_2 >= delta N, Phi_3 = F(th) >= -eps N, f_1, f_2 = +-(dN,-dN,0), d small against delta, eps small against d^2. Then K^{-1} is given by the dressed formula up to e^{-kappa N} (Theorem CC), and the two heights have the law of Theorem DD: integers (K_1,K_2) with weights W_j e^{-s(m+j/2+z)^2}, plus independent gas noise.
**Order of reading.** PROOF.md (Theorem Y), DRESSED.md (kernel, Lemmas 1-2, CC), POSITIVE.md (Lemmas 6-7, EE, ranges), THRESHOLD.md steps 1-3 (Lemmas 3-5), STEP4.md (Lemmas 9-11).

| Step | Result of the read |
|---|---|
| Lemma 1, 2: jump, cancellation on both rays | correct; exact inverses confirm sign and factor |
| CC, levels | uses inequality (*) of Theorem Y slightly outside its cone. Only a_3 is changed, with coefficient \|D(.)\| on lines at distance 2/3 from the poles, which is bounded; so the change is O(eps N) |
| CC, size of S* | from \|\|(1+G^{1/2}CG^{1/2})^{-1}\|\| <= 1 (EE); needs L, z real or \|Im L\| <= pi/2 |
| Lemma 3: factor 1 or e^L | correct. Side: junction (d,-d,0) has factor 1. STEP4.md had f_1, f_2 exchanged: **corrected**, with the charts in Lemma 9 |
| Step 3: trace | **argument added**: the shift of the critical loops does not cross the pole of H. With the wrong chart pair an extra term tr X would appear |
| Step 3: all L | near columns as in Theorem L (good twist L', then three circles). The bounds are now e^{O(eps)N} instead of O(1), because j has mean O(eps N); this is harmless if eps is small against kappa |
| Lemma 9: non-critical products | levels at x = 0 and Lipschitz continuity on T; needs d << delta |
| Lemma 10 | correct for real mu; the gas factor has a positive limit |
| Lemma 11 (b): shift | pole crossed in exactly one of the two terms; this gives the identity. Needs eps << d^2 |
| Lemma 11 (c): (1+gB)^{-1} | **replaced** by a localisation argument; norms measured: independent of d up to 32 |

**Still weak.** No explicit constants. Localisation at the ends of T is a compactness argument. Theorem Y itself uses interval arithmetic for its one-variable inequalities.
**Not covered here** (see THRESHOLD_PROOF.md for all sides and all gas points in the logarithmic window). Sides not nearly equal; gas points at a distance from the neck that is not small; j comparable with N beyond eps N.
**Independent evidence.** pinch4.out (law, registered in advance, 1.7e-6 to 1.8e-4, including three different sides); dressed_scan.out (inverse, to 2e-12); step4b.out; trace_id.out; positive.out; referee_thr.out.
