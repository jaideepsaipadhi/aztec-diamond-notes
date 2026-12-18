import numpy as np, pickle
d=pickle.load(open('g2b.pkl','rb')); WU0,WV0=d['WU'],d['WV']; M=12
for r in range(12):
    n=96+r; tu,tv=1-n,1; iu=(np.arange(M)[:,None]-tu)%M; iv=(np.arange(M)[None,:]-tv)%M
    open(f'g2b_w_{r}.txt','w').write(' '.join(map(str,np.ravel(WU0[iu,iv])))+'\n'+' '.join(map(str,np.ravel(WV0[iu,iv]))))
