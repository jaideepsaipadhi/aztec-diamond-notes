# Translation of the weights (request 3): derivation
Fock weights on a minimal graph, curve R, angles alpha_T of the train tracks T, parameter t in the real torus: K(w,b) = E(alpha,beta)/(theta(t+d(f)) theta(t+d(f'))), f, f' the faces of the edge, d = discrete Abel map: crossing T from left to right adds u(alpha_T) (Berggren-Borodin 2306.07482, section 5.4; formulas (3.3), (3.4) give the angles from the edge weights). Every generic doubly periodic weight is gauge equivalent to one of this form.
**Statement.** If the weights are translated by a lattice vector v (same angles after translation), the shift e of the discrete Gaussian changes by d(f_0+v)-d(f_0), up to sign convention, f_0 a fixed face.
*Proof.* The translated weights are K'(w,b) = K(w+v,b+v). d is additive along paths, so d(f+v) = d(f) + [d(f_0+v)-d(f_0)] because the angles met by a path are the same after the translation. Hence K' is the Fock weight with t' = t + d(f_0+v)-d(f_0) and the same angles.
 In Berggren-Nicoletti (18)-(20) the shift is t (Riemann constant minus the image of the divisor D) plus terms that depend only on the angles and on N. So e' - e = t' - t. QED
 If v does not preserve the assignment of angles to tracks, the labels in (18) move as well, and their terms have to be changed accordingly.
Numbers: error 6e-4 for five translations of the genus 2 model (NOTES 10.1). Genus 1, angles 0..3/4: t moves by multiples of 1/4: Remark 4.18.

# Torsion of the chain (used in SHUFFLE.md, TILT.md)
A step of urban renewal keeps t at the inactive faces and changes t_f by alpha+gamma-beta-delta at the active ones (Fay). For the angles 0, 1/4, 1/2, 3/4 this is 1/2. So two steps are t -> t+1/2 and four steps the identity; k+t is conserved. Check: torsion_check.out, 1e-15.
