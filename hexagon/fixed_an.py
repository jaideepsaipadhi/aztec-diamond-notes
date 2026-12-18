import numpy as np,pickle,itertools,os
lab={'hexw2':{'Y':[8,1,0],'X':[2,4,3],'K':[7,6,5]},'hexw':{'Y':[0,1,8],'X':[2,3,4],'K':[7,5,6]}}
L={f:pickle.load(open(f+'_abs.pkl','rb'))['L'][0] for f in lab}
q={f:2/pickle.load(open(f+'_abs.pkl','rb'))['ImB'] for f in lab}
w=lambda x:(x+.5)%1-.5
def est(f,k):
    fn='f_%s_%d_%d_%d.log'%(f,*k)
    if not os.path.exists(fn) or os.path.getsize(fn)==0: return None
    p=np.loadtxt(fn)[:,1]; K=len(p); s=np.r_[p,p,p]; k0=int(np.argmax(np.convolve(s,np.ones(15),'same')[K:2*K]))
    mass=lambda m: sum(p[(k0+81*m+d)%K] for d in range(-40,41))
    Pm,P0,Pp=mass(-1),mass(0),mass(1)
    return ((1+np.log(Pp/P0)/(np.pi*q[f]))/2 if Pp>Pm else -(1+np.log(Pm/P0)/(np.pi*q[f]))/2), max(Pm,Pp)
seq={'a':[(54,54,54),(55,54,54),(56,54,54)],'b':[(54,54,54),(54,55,54),(54,56,54)],'c':[(54,54,54),(54,54,55),(54,54,56)]}
inc={}
for f in lab:
    inc[f]={}
    for s,ks in seq.items():
        E=[est(f,k) for k in ks]
        inc[f][s]=[w(E[i+1][0]-E[i][0]) for i in range(2) if E[i] and E[i+1]]
        print(f,s,"steps",np.round(inc[f][s],4),"sat",[None if e is None else '%.1e'%e[1] for e in E])
def pred(f,r,ru):
    F,G,sg,oF,oG,dF,dG,h=ru
    return sg*(L[f][lab[f][F][(oF+dF*r)%3]]-L[f][lab[f][G][(oG+dG*r)%3]])/2+h/2
rules=[(F,G,sg,oF,oG,dF,dG,h) for F,G in itertools.combinations('XYK',2) for sg in(1,-1) for oF in range(3) for oG in range(3) for dF in(1,-1) for dG in(1,-1) for h in(0,1)]
for s in 'abc':
    res=[]
    for ru in rules:
        e2=[w(pred('hexw2',r,ru)-v) for r,v in enumerate(inc['hexw2'][s])]
        e1=[w(pred('hexw',r,ru)-v) for r,v in enumerate(inc['hexw'][s])]
        if e2 and e1: res.append((np.sqrt(np.mean(np.square(e2))),np.sqrt(np.mean(np.square(e1))),ru))
    res.sort(key=lambda t:t[0]); print(s,"hexw2-fit -> hexw blind:",[(round(a,4),round(b,4),r) for a,b,r in res[:3]])
