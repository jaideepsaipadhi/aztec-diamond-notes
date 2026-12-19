import numpy as np,pickle,itertools,os
W='hexw2'
lab={'Y':[8,1,0],'X':[2,4,3],'K':[7,6,5]}
L=pickle.load(open(W+'_abs.pkl','rb'))['L'][0]; q=2/pickle.load(open(W+'_abs.pkl','rb'))['ImB']
def E(k):
    p=np.loadtxt('f_%s_%d_%d_%d.log'%(W,*k))[:,1]; K=len(p); s=np.r_[p,p,p]; k0=int(np.argmax(np.convolve(s,np.ones(15),'same')[K:2*K]))
    mass=lambda m: sum(p[(k0+81*m+d)%K] for d in range(-40,41))
    Pm,P0,Pp=mass(-1),mass(0),mass(1)
    return (1+np.log(Pp/P0)/(np.pi*q))/2 if Pp>Pm else -(1+np.log(Pm/P0)/(np.pi*q))/2
w=lambda x:(x+.5)%1-.5
A={};B={}
for c in (54,55,56):
    e=[E((54+i,54,c)) for i in range(3) if os.path.exists('f_%s_%d_54_%d.log'%(W,54+i,c))]
    st=[w(e[i+1]-e[i]) for i in range(len(e)-1)]; st=st+[0.5-sum(st)] if len(st)==2 else st
    for i,s in enumerate(st): A[(i,c-54)]=s
    e=[E((54,54+i,c)) for i in range(3) if os.path.exists('f_%s_54_%d_%d.log'%(W,54+i,c))]
    st=[w(e[i+1]-e[i]) for i in range(len(e)-1)]; st=st+[0.5-sum(st)] if len(st)==2 else st
    for i,s in enumerate(st): B[(i,c-54)]=s
print("f-steps (a mod3, c mod3):",{k:round(v,4) for k,v in sorted(A.items())})
print("g-steps (b mod3, c mod3):",{k:round(v,4) for k,v in sorted(B.items())})
forms=[(u,v,o) for u in range(3) for v in range(3) for o in range(3)]
for name,T in (('a',A),('b',B)):
    ks=sorted(T); res=[]
    for F,G in itertools.product('XYK',repeat=2):
        for f1 in forms:
            for f2 in forms:
                for sg in (1,-1):
                    pr=[sg*(L[lab[F][(f1[0]*i+f1[1]*j+f1[2])%3]]-L[lab[G][(f2[0]*i+f2[1]*j+f2[2])%3]])/2 for i,j in ks]
                    err=[w(p-T[k]) for p,k in zip(pr,ks)]
                    for h in (0,.5):
                        e2=[w(x+h) for x in err]; res.append((np.sqrt(np.mean(np.square(e2))),F,G,f1,f2,sg,h))
    res.sort(key=lambda t:t[0]); print(name,len(ks),"entries; best:",[(round(r[0],4),)+r[1:] for r in res[:4]])
