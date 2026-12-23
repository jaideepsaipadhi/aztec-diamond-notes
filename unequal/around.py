"""Go once round the gas region of O_j along its boundary (liquid side): x(theta), theta on O_j, from F'=F''=0 on the oval, moved slightly outwards. Print the cyclic sequence of cells:
p-type: 'A i' (lam<c+, only chart i) or 'B ij' (lam>c+, merging pair ij); dual for q."""
from localtop import *
import sys
def cyc(seq):
    o=[]
    for s in seq:
        if not o or o[-1]!=s: o.append(s)
    if len(o)>1 and o[0]==o[-1]: o.pop()
    return o
CASES=[(.4,(1.5,1.5,1.),(1.21,-1.21,0.)),(.4,(2.,1.75,1.25),(1.67,-1.4,-.27)),(.65,(1.5,1.5,1.),(1.15,-1.15,0.)),(.4,(2.5,2.,1.5),(2.17,-1.6,-.57))]
for tau,a,xs in CASES[int(sys.argv[1]):int(sys.argv[2])]:
    S=Lev(tau,a); graph(S); a_=np.array(a); xs=np.array(xs); L=S.l[:,-1,:]; G=S.G[-1]
    for j,sg in ((0,1),(1,-1)):
        ctr=sg*xs; 
        def gas(x):
            f=sg*G+x@L; return ((f>np.roll(f,1))&(f>=np.roll(f,-1))).sum()==2
        if not gas(ctr): ctr=-ctr
        P=[];Q=[]; e1=np.array([1,-1,0])/2**.5; e2=np.array([1,1,-2])/6**.5
        for ph in np.linspace(0,2*np.pi,37)[:-1]:
            d=np.cos(ph)*e1+np.sin(ph)*e2; r=0.
            while gas(ctr+r*d): r+=.01
            x=ctr+(r+.03)*d
            if (abs(x)>=a_*.995).any(): P.append('side');Q.append('side'); continue
            lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; pr=''.join(str(l) for l in range(3) if l!=po); P.append('?' if abs(lam-cp)<.05 else ('A%d'%po if lam<cp else 'B'+pr)); pr=''.join(str(l) for l in range(3) if l!=qo); Q.append('?' if abs(lam-cm)<.05 else ('a%d'%qo if lam>cm else 'b'+pr))
        f=lambda s:cyc([v for v in s if v!='?']); print("RES tau",tau,"a",a,"oval",j+1,"centre",np.round(ctr,2),"| p-cells round the gas region:",f(P),"| q-cells:",f(Q),flush=True)
