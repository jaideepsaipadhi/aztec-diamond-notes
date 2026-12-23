"""K^{-1}(b,w) near the centre: 2 Re[T(c,c)+T(c,conj c)] with corrector, against exact entries. err relative to 2(|T1|+|T2|)."""
from centre5 import *
tau=.4;a=(1.5,1.5,1.)
D={'0/.25':((.0,.0,.0),(.25,-.1,-.15)),'0/.5':((.0,.0,.0),(-.2,.5,-.3)),'-.2/.2':((-.2,.1,.1),(.2,-.1,-.1)),'-.4/.4':((-.4,.2,.2),(.4,-.3,-.1)),'.6/B':((-.3,.6,-.3),(.3,-.5,.2))}
def pair(S,N,b,w,QQ):
    p=S.prep(N,b,'b'); q=S.prep(N,w,'w'); A=lambda pp,Th:(lambda l,f0,f1:l*(f0+f1))(*S.amp(pp,Th)); T=[]
    for cj in (0,1):
        aw=np.conj(q['ab']) if cj else q['ab']; gb=A(p,lambda s:QQ(aw-S.ab(s))); 
        gw=A(q,lambda s:QQ((S.ab(s) if not cj else S.ab(s))-(np.conj(p['ab']) if cj else p['ab']))); gw=np.conj(gw) if cj else gw
        # constants: kappa=Theta h h, h=hh^{1/2}s^{-1/2}; g=sqrt(2pi/N) F''^{-1/2}/(2 pi i)
        cb=np.sqrt(S.h00/(-p['sg']*S.Gh(0j,0*p['x'])*p['sg']*-1+0j))*np.sqrt(2*np.pi/N)/(2j*np.pi); cw=np.sqrt(S.h00/(-S.Gh(0j,0*p['x'])+0j))*np.sqrt(2*np.pi/N)/(2j*np.pi); cw=np.conj(cw) if cj else cw
        hs=np.sign(S.h2(np.array([S.c0.real+0j]))[0].real) if cj else 1.      # h(conj)=conj h if h^2>0 on the real axis, -conj h if h^2<0
        T.append(hs*gb*gw*cb*cw*QQ(aw-p['ab']))
    return T
if __name__=='__main__':
    for N in map(int,sys.argv[1:]):
        acc={k:[] for k in D}
        for t in (.1,.35):
            S=Cs(tau,a,t); A_=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A_); QQ=Theta(S,(-t+N*S.H,-t-N*S.H))
            for k,(xb,xw) in D.items():
                fb=np.round(N*np.array(xb)).astype(int); fb[2]=-fb[0]-fb[1]; fw=np.round(N*np.array(xw)).astype(int); fw[2]=-fw[0]-fw[1]; bs=[tuple(int(v) for v in fb+np.eye(3,dtype=int)[i]) for i in range(3)]; w=tuple(int(v) for v in fw+np.array([0,-1,0])); G=X.solve([w],[(b,0) for b in bs]); P=[];Z=[]
                for b in bs: T1,T2=pair(S,N,b,w,QQ); P.append(2*np.real(T1+T2)); Z.append(2*(abs(T1)+abs(T2)))
                P=np.array(P);Z=np.array(Z); sg=np.sign((G*P/Z**2).sum()); acc[k].append((((sg*G-P)/Z)**2).mean())
        print("RES N",N," | ".join("%s: %.3f"%(k,np.sqrt(np.mean(v))) for k,v in acc.items()),flush=True)
