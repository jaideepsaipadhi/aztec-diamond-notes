Registered before running blind3.py: the two-gas law at NON-central gas points (Theorem BB, candidate, claims it for every interior gas point; all earlier tests used the centres).
Same zero-parameter prediction as blind2.md, with the faces f_1, f_2 moved away from the centres in two different directions until about 60% of the central gap is left. Only the noise laws change: Y_f from the regular hexagon at t+d(f). Q and z are those of blind2 (they must NOT depend on the faces). One integer translation is free.
Faces (from 'blind3.py X points', no law computed yet):
 A tau=.4 (1,1.5,2.5): N=12 (-21,18,3),(21,-17,-4); N=16 (-28,24,4),(28,-23,-5)
 B tau=.5 (1,1,1.75):  N=24 (-26,26,0),(26,-25,-1); N=32 (-35,35,0),(35,-33,-2)
 C tau=.4 (1,2,3):     N=8 (-18,13,5),(18,-13,-5);  N=12 (-27,20,7),(27,-19,-8)
t=.05,.2,.4,.7. PASS per shape: total variation (max over t) at the larger N below .02, and both alternatives (Q12=0; H=0) at least 3 times worse. The errors should be larger than in blind2, because the local gap is about half.
