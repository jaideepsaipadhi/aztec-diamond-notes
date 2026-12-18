import numpy as np, pickle, itertools
sets={'hexw2':(-0.14862,0.707597231269876),'hexw':(0.01199,0.9645798637982956)}
data={k:pickle.load(open(f'{k}_abs.pkl','rb')) if False else None for k in sets}
import os
Ls={}
for k in sets:
    try: Ls[k]=pickle.load(open(f'{k}_abs.pkl','rb'))['L'][0]
    except Exception: pass
# hexw pkl may not exist yet (background); fall back to printed L
Ls.setdefault('hexw',np.array([0.4185,0.417,0.2773,0.0676,-0.0116,-0.1277,-0.1785,-0.3605,-0.5022]))
wrap=lambda x:(x+.5)%1-.5
opts=[None]+list(range(9)); out=[]
for D_,s,h,X,Y in itertools.product((0,.5),(1,-1),(0,1),opts,opts):
    if X is not None and X==Y: continue
    errs=[]
    for k,(emeas,uD) in sets.items():
        L=Ls[k]; u=lambda i:0.0 if i is None else -L[i]+L[5]     # Re u(p_i) with base p_5
        val=s*((D_-uD+u(X)-u(Y))/2)+h/2
        errs.append(abs(wrap(val-emeas)))
    out.append((max(errs),D_,s,h,X,Y,errs))
out.sort(key=lambda t:t[0])
for o in out[:8]: print("maxerr %.4f Δ=%.1f s=%d h=%d X=%s Y=%s"%o[:6], np.round(o[6],4))
print("hypotheses",len(out))
