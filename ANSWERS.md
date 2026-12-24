# Professor Nicoletti's questions and where they stand (23 December 2026)
"Candidate proof" = written out and re-read only inside this project. Nobody outside has checked any of it.

Checked against the wording of his emails (July, August, November). He asked for numerics and a precise conjecture, and said that he does not suggest going for proofs now.

| # | Request | Status |
|---|---|---|
| 1 | Compute the discrete component numerically (theta functions, Schottky uniformization), large samples | Done, genus 1, 2, 3. Periods from the spectral curve directly, not by Schottky uniformization |
| 2 | Use the spatial average for the height | Done; Theorem 1.2 and Remark 4.18 confirmed |
| 3 | Translation of the weights, via (3.3), (3.4) of arXiv:2306.07482 | Done: the shift moves by the discrete Abel map; unequal/TRANSLATION.md, numbers to 6e-4 (NOTES 10.1) |
| 4 | Aztec diamond: verify the relation between the shift and (100), first variation of the second term | Done. Weights of section 4.6: proof written for heights up to delta_0 n (shuffling manuscript). F_2 exactly quadratic for any weights and genus (free energy manuscript). Genus 1 with other t: numbers. Genus 2: numbers, F_1 only through the mean. Theorem 2 of arXiv:2405.20284 was not used; the kernel formula of that paper was |
| 5 | Generalize the check to hexagons with periodic weights | Done for one angle per family. **Not done** for general periodic weights (several angles per family): scale and step laws only, the constant is missing |
| 6 | "Going backwards" from the free energy to a formula in spectral data | Done for the same class: F_1'(0) = -(4 pi/tau) t, e_0 = -t. Stated as Conjecture 7.1 in the free energy manuscript, with numbers to 1e-10. Candidate proofs (unequal/RATIO.md, Dec 23): the (100) form (Theorem GF: F_2 exactly quadratic, F_1 exactly linear, e_0 = -t), and the pointwise law P(k) = DG(k)(1 + O(e^{-c sqrt N})) via complex twists, for tau <= 1 under (S); checked numerically at complex twist (hexC). Unchecked by anyone else. Error e^{-cN} would need window-size (B), open |
| 7 | General macroscopic polygons: a precise conjecture for the shift, checked numerically | **Not done.** Only hexagons of the class (one and two gaseous regions) and boundary dents of bounded size (NOTES 12.43-12.49) |
| 8 | Domino shuffling on the GPU | Written, checked on CPU, compiles for CUDA; **never run on a GPU** (code/GPU.md) |

## 5 and 6: equation (100) for the hexagon
Regular or unequal hexagon, one gas region, Fock weights with one angle per family: curve C/(Z+i tau Z), parameter t (position of the divisor). l_1 = side crossed by the cut. Heights of the gas region, averaged over a window as you suggested:
 k in Z - l_1/2 (label), d = k + c(t) (average height minus its limit shape value, regular hexagon),
 **log Z_{N,d} = A_N - (2 pi/tau)(k+t)^2 = A_N - (2 pi/tau)(d+s(t))^2,**   s(t) = t-c(t) = tau sum_n (-1)^{n+1} sin(6 pi n t)/sinh(3 pi n tau).
* F_2(d') = -(2 pi/tau) d'^2 and F_1(d') = -(4 pi/tau) s(t) d'. Numerically this is exact also for d proportional to N (up to d/N = .097 tested), not only to second order: F_2 has no further terms.
* The constant e_0 which Conjecture 4.16 leaves open is **-t** for the integer label, mod 1; the N-dependent part is the limit shape value l_1/2.
* Evidence, without fitted constants: unequal/macro.md, fourth registered test, 6 of 6 series; mean heights agree to 1e-10; for odd N a change of the shift by .001 would be seen. Three earlier registered tests failed and are recorded there, with reasons.
* At fixed k the formula is a rewriting of Theorems H and FF (candidate proofs). For d proportional to N there is a heuristic argument only. The formula for c(t) was found numerically and then derived (unequal/aztec_macro.md).
* unequal/bn45.md is an older test; for even sides it was circular (corrected there).
## 4 again: equation (100) for the Aztec diamond, d proportional to n
unequal/aztec_macro.md. Genus 1 weights, B = i b, parameter t; the two-periodic weights of section 4.6 are t = 0, 1/4, 1/2, 3/4.
 **log Z_{n,d} = A_n - (pi/b)(d+s(t))^2,**  s(t) = -b sum_m sin(8 pi m t)/sinh(4 pi m b),  d = average facet height minus its limit shape value, d in Z + (0 or 1/2) + t - s(t).
* For the two-periodic weights s = 0: F_1 = 0 and F_2(d') = -(pi/b) d'^2 exactly; the constant e_0 sits only in the lattice Z + r/4 of the possible heights.
* Numerical, registered test 5 of 5 series (one marginal), d/n up to .03 (.02 for b=.5). For the weights of section 4.6 there is now a proof for d up to delta_0 n (below); for other t only numbers.
* The offset of the average gas height is (b/2 pi) times the average of (log theta)' over the classes of faces: derived in the same file, also for the hexagon.
## Why F_2 is quadratic (unequal/QUADRATIC.md, Theorem JJ, candidate proof)
For the Aztec diamond with any doubly periodic weights, genus g: F_2(d') = F_2(0) - pi d'^T (Im B)^{-1} d' exactly, for d' in a neighbourhood of 0. Changing the heights of the gas regions adds a holomorphic differential to the action; the curve does not change, and heights and forces are both periods, so both are linear.
 The gas heights, or only their averages, may be prescribed on small windows (unequal/WINDOW.md, Theorem KK, candidate proof), so F_2 is a statement about window averages, as in your suggestion.
 Only the leading order; the statement on F_1 for macroscopic d' is numerical.
 The method (dual field, count of zeros) is that of Bobenko-Bobenko, arXiv:2407.19462; the step with non-zero a-periods and the exact quadratic were not found in a short search. Tested numerically for macroscopic heights in genus 1 only; genus 2 only for heights of order 1 (unequal/genus2_macro.md).
The same holds for hexagons with one gas region and one angle per family, three different sides allowed: F_2(d') = F_2(0) - (2 pi/tau) d'^2 near 0 (unequal/WINDOW.md, section 5, candidate proof). With heights prescribed only on windows: condition (O) turned out false in general and is no longer used (free energy manuscript, remark before section 7).
## No further terms at all, for d up to order sqrt(n) (unequal/SHUFFLE.md, unequal/LABEL.md, candidate proof)
One step of domino shuffling leaves the heights of half of the faces unchanged, so the law of the gas height label changes only by e^{-cn} per step. Together with Theorem 1.2:
 **P_n(k)/P_n(0) = discrete Gaussian ratio * (1+O(e^{-cn})) for |k| <= c sqrt(n),** for the weights of section 4.6 and all weights that are periodic under urban renewal. For other weights Theorem 1.2 would have to hold locally uniformly in the divisor (not checked).
(Second version after a hostile read; standard estimates for the inverse matrix in the gas region and for cumulants are quoted.)
**For the weights of section 4.6 the same for |k| <= delta_0 n** (unequal/TILT.md, Theorem MM, corrected in NOTES 12.144 and 12.145; the current proof is in the shuffling manuscript): F_2 exactly quadratic, F_1 exactly linear, no further terms. Point: with a pull proportional to n the inverse Kasteleyn matrix still decays in the gas region (checked exactly at n=32). For other weights open.

## Not done
* A proof that F_1 is exactly linear for heights proportional to N, for weights other than those of section 4.6 (numerical only).
* The constant e_0 for hexagons with several angles per family. Scale and step laws are known there numerically (NOTES 12.44), the constant is not.
* Polygons whose corners are macroscopic: no conjecture with a checked constant.
* A run of the GPU sampler on an actual GPU.
* The transition from one to two gas regions was not asked for. It is announced as future work by van Horssen-Kuijlaars, see unequal/LITERATURE.md.

## Update Dec 24 (ratio method)
* One gas region, one angle per family: Theorem GF ((100) form: F_2 quadratic, F_1 linear, e_0 = -t) and the pointwise discrete-Gaussian law with error e^{-cN}, candidate proofs (unequal/RATIO.md). Regular hexagon: every tau > 0, no hypothesis ((S) proved by reflection + maximum principle; (C1), (C2) proved for all tau via midpoint lines and theta products). Other sides: under (S), via Theorem FF.
* Two gas regions: shift e_0 = -t(1,1) from Theorem BB (o(1)); the ratio method does not extend (unequal/GENUS2_PARAMETRIX.md: levels pinned at the branch point). Link to F_1'(0) open.
* None of this has been checked outside the project.
