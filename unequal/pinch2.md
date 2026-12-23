# Threshold law, corrected formula. Registered before running pinch2.py on the shapes below
   weight(j) = G(j+1) (2 pi)^{-j/2} (2 e1^2 |F''(th)|)^{-j^2/2} e^{-2 F(th) j},  j = 0,1,2,...     (notation of pinch.md)
   (K_1,K_2) = (m, m+j) with probability ~ weight(j) exp(-s (m+j/2+z)^2),  z = t - (1/2) sum_k (p_k-q_k) a_k, s = 2 pi/tau.
 One Selberg integral over j points near th with the weight e^{-2F}; the partner points are the images under u -> u+1, so the pairs contribute (zeta_i-zeta_k)^2 / e1^2 and every point 1/e1.
 This is the weight of the "birth of a cut" in random matrix theory (Eynard 2006, Claeys, Mo, Bertola-Lee), here for the number j of paths through the neck between two gas regions.
**How it was found:** after the failure of pinch.md, from the scaling of the first weight of the two-gas law, then checked on 8 of the old shapes (pinch2_explore.out): errors .0002-.005 where j<=1 dominates, against .0004-.027 for the two-gas law; .02-.03 where j=2 is important (the expansion of F at th is then too short). The orientation (j added to K_2) was fixed there. So these 8 are not a test.
**Test** on new shapes with three different sides and new tau (weights j=0,1 before the theta factor):
 tau=.35: (17,23,33) [.617,.383], (12,16,22) [.995,.005];  tau=.45: (17,21,29) [.770,.230], (12,18,24) [.470,.530], (14,20,26) [.862,.138];  tau=.55: (21,29,37) [.167,.832], (21,29,35) [.892,.108], (15,21,25) [.959,.041].
 t=.05,.2,.4,.7. PASS: (i) total variation (max over t) < .01 in all 8 cases; (ii) in every case where the two-gas law has an error > .004, the new formula is at least twice as good; (iii) the one-gas law is at least 5 times worse in the cases with weight(1) > .1.
