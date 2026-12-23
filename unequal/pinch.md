# At the threshold: the gas region splits one path at a time. Registered prediction (written before pinch_blind.py was run on exact data)
**Picture.** Regular side of the threshold: F = log|R| (N absorbed) on the inner oval of the double cover has six extrema; the pair th (maximum), th+1 (minimum), F(th+1) = -F(th), belongs to the centre x=0 of the hexagon. The error terms of the one-gas formula that see the finite size come from zeta near th, eta near th+1: size e^{-2F(th)}/(N...). They stop being small when -2F(th) ~ log N, i.e. slightly beyond the geometric threshold F(th)=0. The j-th order term of the Fredholm determinant is an integral over j points near th and j points near th+1 with a squared Cauchy determinant; expanding at th, th+1 gives two Gaussian Selberg integrals.
**Prediction** (no free constant). s = 2 pi/tau, z = one-gas parameter (+t convention of blind2: z = t - (1/2) sum_k (p_k-q_k) a_k), a = half-widths, F'' = F''(th), e1 = |Eh(0,1)| with Eh'(0)=1, G = Barnes function:
   weight(j) = G(j+1)^2 (2 pi)^{-j} (e1^2 |F''|)^{-j^2} e^{-2 F(th) j},  j = 0,1,2,...
   P(K_1 = m+j, K_2 = m) ~ weight(j) exp(-s (m+j/2+z)^2)      (or K_1, K_2 exchanged: ONE global choice)
   (h(-f),h(f)) = (Y_{-f}+K_1, Y_f+K_2) up to an integer translation, Y = the independent gas noises of the regular hexagon.
 Meaning: j paths cross the neck between the two gas regions. j=0 fixed: one-gas law. Many j: should go over into the two-gas law.
**Status of the derivation:** heuristic. In particular the constant (2 pi)^{-j} assumes that the l-free factor in the trace formula is a Cauchy kernel with residue 1 and the same prime form.
**Test.** Sides (n,n,m): tau=.5, n=20, m=32,34,36 and n=28, m=44,46,48; tau=.4, n=12, m=20,22,24 and n=16, m=26,28,30. Faces = nearest to the gas centres of the genus 2 curve. t=.05,.2,.4,.7. Predicted weights: pinch_blind.py ... table.
 PASS: with one global choice of the exchange, total variation (max over t) below .03 in all 12 cases; and in the 8 cases where weight(0) < .95 the one-gas law is at least 5 times worse. The two-gas law is reported for comparison, without a criterion.

**Result (pinch_blind.out): FAILED.** Error above .03 (max over t) in all 12 cases; the one-gas criterion fails too. The two-gas law was accurate in all 12 cases (.0001-.016).
What was wrong: the points near th+1 are not independent of the points near th; there is one Selberg integral, not two. The first weight scales like N^{-1/2}, not N^{-1}. Corrected formula: pinch2.md.
