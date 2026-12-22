import json,sys,numpy as np
import kernel
from rate import rate
C={'B':[(6,45),(9,48),(3,45)],'C':[(9,48),(6,42),(9,45)]}
if sys.argv[1]=='pre':
    P={'%s %s %d %d'%(W,ty,*c):rate(W,ty,*c) for W in ('hexw2','hexs102') for ty in C for c in C[ty]}
    json.dump(P,open('prereg_rate.json','w'),indent=0); [print(k,v['rate'],round(v['sL']-v['sR'],3)) for k,v in P.items()]
else:
    kernel.CASES=C; from concurrent.futures import ProcessPoolExecutor
    P=json.load(open('prereg_rate.json')); V={}
    for N in (54,108,162):
        Q=[(W,N,ty,c) for W in ('hexw2','hexs102') for ty in 'BC' for c in [(None,None)]+C[ty]]
        with ProcessPoolExecutor(2) as ex: R=dict(zip(Q,ex.map(kernel.job,Q)))
        for q,f in R.items():
            if q[3][0] is None: continue
            r=f/R[(q[0],N,q[2],(None,None))]; V.setdefault('%s %s %d %d'%(q[0],q[2],*q[3]),[]).append(min(max(abs(r[j]*np.exp(-2j*np.pi*j*s/243)-1) for j in (1,2,3)) for s in range(243)))
        print("done",N,flush=True)
    for k,v in V.items(): print("%-16s predicted %.5f measured %.5f %.5f  values %s"%(k,P[k]['rate'],*[np.log(v[i]/v[i+1])/54-.5*np.log((i+2)/(i+1))/54 for i in (0,1)],' '.join('%.2e'%x for x in v)),flush=True)
