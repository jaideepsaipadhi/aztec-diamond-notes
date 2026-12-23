First registered test (twogas_test.md): NOT DECIDED. At tau=.3 only 4 values of k carry mass; the fit was underdetermined and the run stopped with a singular matrix. My design error.
Also: a double-precision map up to N=180 gave probabilities far above 1; discarded. New solver banddd.c (double-double).
Second test, registered before running twogas_joint2.py. Sides (N,N,2N), tau=.8, faces (-m,m,0),(m,-m,0), m the multiple of 3 nearest to 1.04 N, t=0,1/8,...,7/8, N=48,72,96.
Prediction: with C removed, the joint law is G_t(k) proportional to exp(-(1/2)(k+z)^T Q (k+z)), z = z0 + u t (1,1), u=+1 or -1, the SAME Q and z0 for all eight t (5 parameters and one sign; the masses are normalised).
 PASS if at N=96: max |log G_t(k)-model| < .05 over all k,t with G_t(k) > .01, with at least 16 data points; the maximal misfit falls from N=48 to 96; Q positive definite, |Q12| > .02 Q11, Q11=Q22 up to 5%; Q changes by < 10% from N=72 to 96.
 Control: the same fit with Q12=0 must be clearly worse (at least 5 times).
