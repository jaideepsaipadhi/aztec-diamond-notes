import numpy as np, itertools, pickle
from positions import positions
from positions2 import positions2
from qall import qpoints
w=lambda x:(x+.5)%1-.5
e0={'hexw2':-0.14836,'hexw':0.01145,'hexw7':0.07332}
data={}
for W in e0:
    d,o=positions(W); _,j,p,DB3=positions2(W); Q=qpoints(W)
    Sinf=sum(o['Pinf'])
    ub=[]
    for k,v in p.items():
        if k in ('R3',) or len(v)!=2: continue
        a,b=v
        B=a if abs(w(2*a+b-Sinf))<abs(w(2*b+a-Sinf)) else b
        ub.append(B)
    ub=sorted(ub)
    data[W]=dict(Sinf=Sinf,ub=ub,Q=Q,DB3=DB3)
    print(W,"unbounded B",np.round(ub,5),"n",len(ub))
pickle.dump(data,open('brdata.pkl','wb'))
co=(-2,-1,0,1,2)
hits=[];N=0
qn=list(data['hexw2']['Q'].keys())
for kB1 in (0,0.5):
  for sB3 in (1,-1):
    for cB in itertools.product(co,repeat=6):     # B1,B3,ub0..ub3
      for sQ in (1,-1,0):
        if sQ+sum(cB)!=0: continue
        for q in (qn if sQ else [None]):
          vals={}
          for W in e0:
            D=data[W]; uB1=0.5*D['Sinf']+kB1; uB3=uB1+sB3*D['DB3']; uQ=(uB1-D['Q'][q]) if q else 0
            vals[W]=sQ*uQ+cB[0]*uB1+cB[1]*uB3+np.dot(cB[2:],D['ub'])
          for h in (0,0.5,1/3,-1/3,1/6,-1/6,0.25,-0.25):
            N+=1
            err=[w(vals[W]+h-e0[W]) for W in e0]
            m=max(map(abs,err))
            if m<6e-4: hits.append((m,q,sQ,cB,kB1,sB3,h,np.round(err,5)))
hits.sort(key=lambda x:x[0]); print("N",N,"hits",len(hits),"chance",round(N*(1.2e-3)**3,3))
for x in hits[:10]: print(x)
