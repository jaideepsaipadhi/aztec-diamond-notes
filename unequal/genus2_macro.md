# Genus 2 test of Theorem JJ, registered before the run
Generic 2x3-periodic weights code/bn23_t20_weights.npy, Im B = [[.7095,.1968],[.1968,.6920]], two gas regions near +-(n/4,n/4). h_1, h_2 = heights averaged over 12x12 boxes (one full period) there. n = 60, 84.
G(l) = log E exp(l.h) for l = 2 pi (Im B)^{-1} delta n, delta in {0,+-.01,+-.02}^2 (25 points), exact determinants, 200 bits.
Prediction: G(l) = c.l + (v_1 l_1^2 + v_2 l_2^2)/2 + log of the generating function of the discrete Gaussian exp(-pi (k-e)(Im B)^{-1}(k-e)), k in Z^2. Unknown: c, e (2+2 numbers), noise v_1, v_2 >= 0 of the averages. Im B is not fitted.
 The diagonal of Im B is partly hidden by v, the off-diagonal entry is not (the noise of distant boxes is independent).
Pass: rms residual < .01 at both n; v_1, v_2 between 0 and .02; with the off-diagonal entry free its fitted value is within 2% of .1968. Control: off-diagonal entry 0 must give a residual at least 20 times larger.
