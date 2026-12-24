# Professor Nicoletti's questions and where they stand (23 December 2026)
"Candidate proof" = written out and re-read only inside this project. Nobody outside has checked any of it.

| # | Request | Status |
|---|---|---|
| 1 | Compute the discrete component numerically with theta functions / Schottky uniformization, compare with samples | Done, genus 1, 2, 3 |
| 2 | Use the spatial average for the height | Done; Theorem 1.2 and Remark 4.18 confirmed |
| 3 | Translation of the weights, via (3.3), (3.4) of arXiv:2306.07482 | Done: the shift moves by the discrete Abel map; derivation unequal/TRANSLATION.md, numbers to 6e-4 (NOTES 10.1) |
| 4 | Aztec diamond: relation between the shift and the expansion (100) | Done. F_2 exactly quadratic (any genus, candidate proof); all terms for the weights of section 4.6 (candidate proof, below); numbers in genus 1 and 2 |
| 5 | The same check for hexagons with periodic weights | Done for one angle per family (below) |
| 6 | "Going backwards" from the free energy to spectral data | Done for the same class: formula below, candidate proof |
| 7 | General polygons: precise conjecture for the shift, checked numerically | **Not completed.** Hexagons of the class (one and two gas regions), boundary dents of bounded size (NOTES 12.43-12.49). Open: polygons with macroscopic corners; the constant for general hexagon weights |
| 8 | GPU domino shuffling | Written and checked on CPU, compiles for CUDA; **never run on a GPU** (code/GPU.md) |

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
* Numerical, registered test 5 of 5 series (one marginal), d/n up to .03 (.02 for b=.5). No proof for d proportional to n.
* The offset of the average gas height is (b/2 pi) times the average of (log theta)' over the classes of faces: derived in the same file, also for the hexagon.
## Why F_2 is quadratic (unequal/QUADRATIC.md, Theorem JJ, candidate proof)
For the Aztec diamond with any doubly periodic weights, genus g: F_2(d') = F_2(0) - pi d'^T (Im B)^{-1} d' exactly, for d' in a neighbourhood of 0. Changing the heights of the gas regions adds a holomorphic differential to the action; the curve does not change, and heights and forces are both periods, so both are linear.
 The gas heights, or only their averages, may be prescribed on small windows (unequal/WINDOW.md, Theorem KK, candidate proof), so F_2 is a statement about window averages, as in your suggestion.
 Only the leading order; the statement on F_1 for macroscopic d' is numerical.
 The method (dual field, count of zeros) is that of Bobenko-Bobenko, arXiv:2407.19462; the step with non-zero a-periods and the exact quadratic were not found in a short search. Tested numerically for macroscopic heights in genus 1 only; genus 2 only for heights of order 1 (unequal/genus2_macro.md).
The same holds for hexagons with one gas region and one angle per family, three different sides allowed: F_2(d') = F_2(0) - (2 pi/tau) d'^2 near 0 (unequal/WINDOW.md, section 5, candidate proof).
## No further terms at all, for d up to order sqrt(n) (unequal/SHUFFLE.md, unequal/LABEL.md, candidate proof)
One step of domino shuffling leaves the heights of half of the faces unchanged, so the law of the gas height label changes only by e^{-cn} per step. Together with Theorem 1.2:
 **P_n(k)/P_n(0) = discrete Gaussian ratio * (1+O(e^{-cn})) for |k| <= c sqrt(n),** for the weights of section 4.6 and all weights that are periodic under urban renewal. For other weights Theorem 1.2 would have to hold locally uniformly in the divisor (not checked).
(Second version after a hostile read; standard estimates for the inverse matrix in the gas region and for cumulants are quoted.)
**For the weights of section 4.6 the same for |k| <= delta_0 n** (unequal/TILT.md, Theorem MM, candidate proof, second version): F_2 exactly quadratic, F_1 exactly linear, no further terms. Point: with a pull proportional to n the inverse Kasteleyn matrix still decays in the gas region (checked exactly at n=32). For other weights open.

## Not done
* A proof that F_1 is exactly linear for heights proportional to N, for weights other than those of section 4.6 (numerical only).
* The constant e_0 for hexagons with several angles per family. Scale and step laws are known there numerically (NOTES 12.44), the constant is not.
* Polygons whose corners are macroscopic: no conjecture with a checked constant.
* A run of the GPU sampler on an actual GPU.
* The transition from one to two gas regions was not asked for. It is announced as future work by van Horssen-Kuijlaars, see unequal/LITERATURE.md.
