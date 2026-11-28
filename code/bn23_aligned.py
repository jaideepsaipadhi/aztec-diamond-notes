"""Re-run the genus-2 model with the weights translated by -tau_n so that the
sampler's centred diamond of size n sees BN's alignment (corner fixed).
tau_n = (1 - n, 1) in diagonal coordinates (derived from the centres of the
two diamonds).  If the mapping is right, e(n+6) - e(n) = -v6 for every n = 6N."""
import sys
import numpy as np
import bn23_drift as D
import g3_sample as GS
from spatial_avg import bfs_tree, coeffs_for, face_graph

WU0 = np.array(D.WU); WV0 = np.array(D.WV); M = WU0.shape[0]


def shifted(n, extra=(0, 0)):
    tu, tv = 1 - n + extra[0], 1 + extra[1]
    iu = (np.arange(M)[:, None] - tu) % M
    iv = (np.arange(M)[None, :] - tv) % M
    return WU0[iu, iv].tolist(), WV0[iu, iv].tolist()


if __name__ == "__main__":
    K = int(sys.argv[1]); ex = (int(sys.argv[2]), int(sys.argv[3]))
    for n in map(int, sys.argv[4:]):
        D.WU, D.WV = shifted(n, ex)
        Z, sizes = D.run(n, K, 900 + n)
        np.save(f'bn23al_Z_n{n}_{ex[0]}_{ex[1]}.npy', Z)
        print(n, ex, sizes, flush=True)
