# Professor Nicoletti's questions and where they stand (23 December 2026)
"Candidate proof" = written out and re-read only inside this project. Nobody outside has checked any of it.

| # | Request | Status |
|---|---|---|
| 1 | Compute the discrete component numerically with theta functions / Schottky uniformization, compare with samples | Done, genus 1, 2, 3 |
| 2 | Use the spatial average for the height | Done; Theorem 1.2 and Remark 4.18 confirmed |
| 3 | Translation of the weights, via (3.3), (3.4) of arXiv:2306.07482 | Done numerically: the shift moves by the discrete Abel map, error 6e-4 (NOTES 10.1) |
| 4 | Aztec diamond: relation between the shift and the expansion (100) | Done numerically, genus 2 (NOTES 10, 10.9) |
| 5 | The same check for hexagons with periodic weights | Done for one angle per family (below) |
| 6 | "Going backwards" from the free energy to spectral data | Done for the same class: formula below, candidate proof |
| 7 | General polygons: precise conjecture for the shift, checked numerically | **Partly.** All hexagons of the class, one gas region; two gas regions; boundary dents of bounded size (NOTES 12.43-12.49). **Open: polygons with macroscopic corners** |
| 8 | GPU domino shuffling | Written and checked on CPU, compiles for CUDA; **never run on a GPU** (code/GPU.md) |

## 5 and 6: equation (100) for the hexagon
Hexagon with half-widths a, sides l_i = a_j+a_k-a_i, one gas region, Fock weights with one angle per family: spectral curve C/(Z+i tau Z), parameter t (position of the divisor). d = height of the gas region minus its limit shape value l_1/2. Then
 log Z_{N,d} = A_N - (2 pi/tau)(d+t)^2 + (exponentially small in N, d fixed).
* F_2'' = -4 pi/tau, the scale; the N-dependent part of the shift is the limit shape height l_1/2 mod 1, as in Conjecture 4.16.
* F_1'(0) = -4 pi t/tau. So the constant which Conjecture 4.16 leaves open is **e_0 = -t** here.
* There are no corrections in powers of 1/N at fixed d.
This is a rewriting of Theorems H and FF (hexproof/PROOF.md, unequal/ONEGAS_PROOF.md; candidate proofs). Test on exact hexagons: unequal/bn45.md. First registered test 7 of 12 series (failures at sizes too small for the predicted error, and one side was named wrongly in the prediction); second 8 of 8, with some loose bounds.
Best case: N=28, tau=.5, t=.1: relative error 4e-8 in F_2'', absolute error 4e-7 in F_1'.
## Not done
* The constant e_0 for hexagons with several angles per family. Scale and step laws are known there numerically (NOTES 12.44), the constant is not.
* Polygons whose corners are macroscopic: no conjecture with a checked constant.
* A run of the GPU sampler on an actual GPU.
* The transition from one to two gas regions was not asked for. It is announced as future work by van Horssen-Kuijlaars, see unequal/LITERATURE.md.
