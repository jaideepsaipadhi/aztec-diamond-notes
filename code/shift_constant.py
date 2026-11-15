"""
The shift constant from the spectral data (Kenyon-Okounkov divisor), against
the measured per-parity offsets of shift_g3 / shift_global.

Measured offset o_p = circular mean over n of parity p of e(n) - (n/2) v, with v
from the curve (no fit).  Data: run_shift2.log (A), run_shift_c.log (C).

Prediction: S0 = sum_k s_k J_k over the divisor D_w of white vertex 0
(divisor_t.py; J_k the normalised oval integral from the oval's lower branch
point, s_k the sheet), and

        o_odd  =  S0 - A/2   (mod 1),        A = u(inf_-).

The -A/2 was found by a lattice scan on configuration A and then tested on C
with nothing refitted.  Even n is NOT explained (see NOTES 7.2).
"""
import numpy as np

AB = np.load('abel_AB_AC.npy')
MEAS = {  # parity-1 offsets and errors, from shift_global-style circular means
    'A': (np.array([0.1169, 0.2056, 0.7923]), np.array([.0019, .0016, .0011])),
    'C': (np.array([0.1901, 0.1788, 0.7704]), np.array([.0024, .0035, .0038])),
}
for ci, (tag, f) in enumerate([('A', 'divisor_A.npy'), ('C', 'divisor_C.npy')]):
    X = np.load(f)
    A, B = AB[ci]
    S0 = sum(r[1] * r[3:] for r in X[0])
    pred = (S0 - A / 2) % 1
    o, se = MEAS[tag]
    z = (((o - pred + .5) % 1) - .5) / se
    print(f"{tag}: predicted {np.round(pred, 4)}  measured {o}  z {np.round(z, 2)}")
