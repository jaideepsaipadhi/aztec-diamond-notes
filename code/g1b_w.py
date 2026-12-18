import numpy as np, pickle, sys
d=pickle.load(open('g1b.pkl','rb')); WU0,WV0=d['WU'],d['WV']; M=12
def shifted(n,ex=(0,0)):
    tu,tv=1-n+ex[0],1+ex[1]; iu=(np.arange(M)[:,None]-tu)%M; iv=(np.arange(M)[None,:]-tv)%M
    return WU0[iu,iv],WV0[iu,iv]
ex=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,0)
WU,WV=shifted(96,ex)
open(f'g1bw_{ex[0]}_{ex[1]}.txt','w').write(' '.join(map(str,np.ravel(WU)))+'\n'+' '.join(map(str,np.ravel(WV))))
