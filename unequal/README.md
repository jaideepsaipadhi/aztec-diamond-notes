**Contents.** PROOF.md: Theorems X, Y (one gas region). TWOGAS.md: the two-gas prediction and its tests. BRANCH.md: Theorem Z (branch point). THEOREM_AA.md: inverse Kasteleyn matrix and local statistics beyond the threshold (one continuous proof). THEOREM_BB.md: inverse matrix, local statistics and candidate proof of the two-gas law, second version (start here; THEOREM_BB_v1.md is superseded). KERNEL2.md: working log; its last part has the open work on the two-gas law (a conjecture). The rest of this file is the first registered prediction, unchanged.

# Hexagons with unequal sides (one-angle class): registered prediction (written before any run)
Hexagon -A_k <= n_k <= B_k, sum A = sum B; opposite sides equal: l_1 = A_2+A_3-B_1 = B_2+B_3-A_1, and cyclic. Same weights (tau,t), angles 1/6,1/2,5/6, p=(7/6,1/2,11/6), q=(1/6,3/2,5/6).
Idea: if there is one gas region, the liquid region is an annulus and covers the half base curve (an annulus) twice; by Riemann-Hurwitz the cover is unramified, so it is the same double cover C/(2Z+i tau Z). Exponents: R = prod Eh(p_k,u)^{A_k} / Eh(q_k,u)^{B_k}.
**Prediction.** E e^{l(h(f0)-m)} = C(l) Th_{l'}(z)/Th_0(z) + exponentially small, with the SAME C(l) as for the regular hexagon and
   z = -t + (1/2) sum_k (p_k A_k - q_k B_k)   (= -t+N/2 for the regular hexagon), l' = l or -l (one global sign).
**Validity (guess).** The odd part of log|R| on the inner oval, first harmonic against third, must still have six sign changes.
**Test** (blind.py): exact determinants, ratio to the regular hexagon with the same (tau,t,N), l = .5, 1, 1.5i. Free: one global sign, one integer m per layout. tau=.3,.45, t=.1,.27, N=8 and 11, six perturbations (dA;dB).
 PASS: error (max over l of |ratio/prediction - 1|) < .02 in every case with N=11, and smaller at N=11 than at N=8 whenever it exceeds 1e-6 at N=8.

**Threshold (one gas region splits into two).** `pinch2.md`: conjectured law for the number of paths through the neck, no free constant, blind test passed on 8 shapes (`pinch2.py`, `pinch2.out`, `pinch_match.py`). `pinch.md`: the first version, which failed its test (`pinch_blind.py`, `pinch_blind.out`, `pinch_diag.py`). `pinch3.md`: the same law without expansion, with a derivation sketch; blind test passed with errors 1e-6 to 2e-4 (`pinch3.py`, `pinch4.py`, `pinch4.out`).
 `DRESSED.md`: the inverse Kasteleyn matrix at the threshold, Theorem CC (candidate proof), with `dressed.py`, `dressed3.py`, `dressed_scan.py`, `dressed_scan.out`, `hexmp.py`.
