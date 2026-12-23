"""PRE-REGISTERED (Theorem R'). Genus 1, SEVERAL angles per family, periodic 3 (columns) x 2 (rows): column strands alpha_m,gamma_m, row strands beta_m,delta_m, all alphas < all betas < all gammas < all deltas on A_0.
Claim: same formulas as Theorem R with the four corner angles x in {alpha_1, gamma_n} (left, right), y in {delta_1, beta_{n+1}} (bottom, top) - the outermost strands; other angles enter only through F, z_n=-t+sum gamma-sum beta and the position.
(1) a_n^2 formula exact (<1e-6). (2) gas centre and every frozen AND quasi-frozen point tested: |error mod 1| at n=36 < .02 and smaller than at n=12 (if that was > .002). (3) liquid: rms error*sqrt n at n=36 below 1.5. Control: replacing the corner angles by those of the second strands must fail (1)."""
import sys,subprocess,numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'../crossing')
from fock import F as Fk
T,t=.4,.17; AL=(0.,.10,.05); BE=(.27,.21); GA=(.45,.55,.50); DE=(.72,.80); w=Fk(T,(0,.25,.5,.75),t); md=lambda x:x-np.round(x)
al=lambda m:AL[(m-1)%3]; ga=lambda m:GA[(m-1)%3]; be=lambda m:BE[m%2]; de=lambda m:DE[(m-1)%2]      # beta strands m=2..n+1
def data(n):
    sa=np.cumsum([0]+[al(m) for m in range(1,n+1)]); sg=np.cumsum([0]+[ga(m) for m in range(1,n+1)]); sb=np.cumsum([0]+[be(m) for m in range(2,n+2)]); sd=np.cumsum([0]+[de(m) for m in range(1,n+1)])
    d=lambda i,j:sa[(i+1)//2]+sb[(j+1)//2-1]-sg[i//2]-sd[j//2]; return d,-t+sg[-1]-sb[-1]
def L(z): k=np.arange(1,14); q=np.exp(-np.pi*T*k*k); return -4*np.pi*(k*q*np.sin(2*np.pi*k*z)).sum()/(1+2*(q*np.cos(2*np.pi*k*z)).sum())
def pred(z,q,x,y): return -(np.angle(w.E(x,q))-np.angle(w.E(y,q)))/np.pi+(L(z-x+y)-L(z))*np.imag(q)/np.pi
def dF(n,i,j):       # poles with multiplicities at face (i,j)
    c={}
    for m in range(1,n+1):
        if m<=(i+1)//2: c[al(m)]=c.get(al(m),0)+1
        if m>i//2: c[ga(m)]=c.get(ga(m),0)+1
        if m<=j//2: c[de(m)]=c.get(de(m),0)-1
    for m in range(2,n+2):
        if m>(j+1)//2: c[be(m)]=c.get(be(m),0)-1
    a=np.array(list(c)); v=np.array([c[x] for x in c])/n; h=1e-6
    return lambda u:sum(vi*(np.log(w.E(ai,u+h)/w.E(ai,u))-np.log(w.E(ai,u-h)/w.E(ai,u)))/(2*h) for ai,vi in zip(a,v)),sorted(c)
def classify(n,i,j):
    f,ps=dF(n,i,j); g=np.real(f(np.arange(800)/800+1j*T/2)); 
    if (np.sign(g)!=np.sign(np.roll(g,1))).sum()>=4: return 'gas',.013+1j*T/2
    for lo,hi in zip(ps,ps[1:]+[ps[0]+1]):
        u=lo+(hi-lo)*(np.arange(400)+.5)/400; v=np.real(f(u+0j)); s=(np.sign(v[1:])!=np.sign(v[:-1])).sum(); fam=lambda x:[k for k,S in enumerate((AL,BE,GA,DE)) if min(abs(x%1-s_) for s_ in S)<1e-9][0]
        if s>=(3 if fam(lo)==fam(hi) else 2): return ('quasi-frozen' if fam(lo)==fam(hi) else 'frozen'),(lo+hi)/2+1e-12j
    rng=np.random.default_rng(1)
    for _ in range(80):
        u=rng.random()+1j*rng.random()*T/2
        for _ in range(50):
            s=f(u)*2e-4/(f(u+1e-4)-f(u-1e-4)); u-=s*min(1,.1/abs(s))
            if abs(s)<1e-10: break
        if abs(f(u))<1e-5 and .004<u.imag<T/2-.004: return 'liquid',u
    return 'edge',None
def table(n,prec):
    d,_=data(n); W=[(i,j) for i in range(0,2*n+1,2) for j in range(2,2*n+1,2)]; B=[(i,j) for i in range(1,2*n,2) for j in range(1,2*n+2,2)]; bi={b:r for r,b in enumerate(B)}; wi={v:r for r,v in enumerate(W)}; th=lambda i,j:w.th(t+d(i,j)); E=[]
    for (i,j),r in wi.items():
        for si,sj in ((1,1),(-1,1),(-1,-1),(1,-1)):
            b=(i+si,j+sj)
            if b in bi: c=al(i//2+1) if si>0 else ga(i//2); e=be(j//2+1) if sj>0 else de(j//2); x,y={(1,1):(c,e),(-1,1):(e,c),(-1,-1):(c,e),(1,-1):(e,c)}[si,sj]; E.append((r,bi[b],w.E(x,y)*(1)/(th(i+si,j)*th(i,j+sj)),i,j,si,sj))
    mid=2*(n//4)+1; iw=2*(n//4); s="%d %d\n"%(len(W),len(E))+"\n".join("%d %d %.17g"%e[:3] for e in E)+"\n%d %d %d %d\n"%(wi[iw,2],wi[iw,2*n],bi[1,mid],bi[2*n-1,mid]); o=subprocess.run(['/tmp/band',str(prec)],input=s,capture_output=True,text=True).stdout.strip().split("\n"); inc=np.zeros((2*n,2*n+3,4))
    for e,l in zip(E,o[:-1]): _,_,_,i,j,si,sj=e; inc[min(i,i+si),(2*j+sj)//2]-=si*np.array(list(map(float,l.split())))
    return np.cumsum(inc,1),float(o[-1])
def corner(n): return dict(L=al(1),R=ga(n),D=de(1),U=be(n+1))
def ratio(z,c): S=lambda x,y:w.th(z-x+y)/w.E(x,y); return S(c['L'],c['D'])*S(c['R'],c['U'])/(S(c['L'],c['U'])*S(c['R'],c['D']))
def one(n):
    H,cr=table(n,250+7*n); z=data(n)[1]; c=corner(n); out=[]
    for X in np.linspace(.04,.96,12):
        for Y in np.linspace(.04,.96,12):
            i=int(round(X*n))*2; j=int(round(Y*n))*2+1
            if i>2*n-2 or j>2*n-1: continue
            k,q=classify(n,i,j)
            if k=='edge': continue
            out.append((k,(round(X,2),round(Y,2)),max(abs(md(H[i,j-1,m]-pred(z,q,c[a[0]],c[a[1]]))) for m,a in enumerate(('LD','LU','RD','RU')))))
    c2=dict(L=al(2),R=ga(n-1),D=de(2),U=be(n)); return n,cr,ratio(z,c),ratio(z,c2),out
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,cr,f,f2,o in ex.map(one,(12,18,24,30,36,48)):
            print("n",n,"(1) exact %.8f formula %.8f control %.8f"%(cr,f,f2))
            for k in ('gas','frozen','quasi-frozen','liquid'):
                e=[x[2] for x in o if x[0]==k]
                if e: print("     ",k,"points",len(e),"max %.1e median %.1e"%(max(e),np.median(e)),"rms*sqrt n %.2f"%(np.sqrt(np.mean(np.square(e))*n)) if k=='liquid' else '',flush=True)
