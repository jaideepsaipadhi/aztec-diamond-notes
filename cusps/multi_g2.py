"""PRE-REGISTERED. Theorem S, genus 2, TWO angles in every family (period 2x2). a_n^2: relative error < 1e-3 (truncated products). Gas facets: at the point of largest gap of each facet, error (max over 4 pairs, mod 1) smaller at n=36 than at n=12 and < .02 at n=36. Formulas as in genus 1; no free choice."""
import sys,subprocess,numpy as np
from concurrent.futures import ProcessPoolExecutor
import liquid; from liquid import G2,L,th,md
import genus2
FA=((-1.9,-1.1),(-.25,-.02),(.55,.85),(2.6,5.)); g=G2(); f=g.f; ab={x:f.A(x) for F_ in FA for x in F_}; al=lambda m:FA[0][(m-1)%2]; be=lambda m:FA[1][m%2]; ga=lambda m:FA[2][(m-1)%2]; de=lambda m:FA[3][(m-1)%2]
def data(n):
    c=lambda h,r:np.cumsum(np.array([np.zeros(2)]+[ab[h(m)] for m in r]),0); sa,sg,sb,sd=c(al,range(1,n+1)),c(ga,range(1,n+1)),c(be,range(2,n+2)),c(de,range(1,n+1)); return (lambda i,j:sa[(i+1)//2]+sb[(j+1)//2-1]-sg[i//2]-sd[j//2]),-g.t+sg[-1]-sb[-1]
def gap(n,i,j,o,logs):
    c={}
    for m in range(1,n+1):
        if m<=(i+1)//2: c[al(m)]=c.get(al(m),0)+1
        if m>i//2: c[ga(m)]=c.get(ga(m),0)+1
        if m<=j//2: c[de(m)]=c.get(de(m),0)-1
    for m in range(2,n+2):
        if m>(j+1)//2: c[be(m)]=c.get(be(m),0)-1
    q=sum(v*logs[o][x] for x,v in c.items())/n; d=np.sign(np.roll(q,-1)-q); mx=q[(d<0)&(np.roll(d,1)>0)]; mn=q[(d>0)&(np.roll(d,1)<0)]; return mx.min()-mn.max() if len(mx)==2 else -1
def run(n):
    d,z=data(n); W=[(i,j) for i in range(0,2*n+1,2) for j in range(2,2*n+1,2)]; B=[(i,j) for i in range(1,2*n,2) for j in range(1,2*n+2,2)]; bi={b:r for r,b in enumerate(B)}; wi={v:r for r,v in enumerate(W)}; tc={}; T=lambda i,j:tc.setdefault((i,j),th(g,g.t+d(i,j))); ec={}; Er=lambda x,y:ec.setdefault((x,y),f.Er(x,y)); E=[]
    for (i,j),r in wi.items():
        for si,sj in ((1,1),(-1,1),(-1,-1),(1,-1)):
            b=(i+si,j+sj)
            if b in bi: c=al(i//2+1) if si>0 else ga(i//2); e=be(j//2+1) if sj>0 else de(j//2); x,y=(c,e) if si==sj else (e,c); E.append((r,bi[b],Er(x,y)/(T(i+si,j)*T(i,j+sj)),i,j,si,sj))
    mid=2*(n//4)+1; iw=2*(n//4); s="%d %d\n"%(len(W),len(E))+"\n".join("%d %d %.17g"%e[:3] for e in E)+"\n%d %d %d %d\n"%(wi[iw,2],wi[iw,2*n],bi[1,mid],bi[2*n-1,mid]); o=subprocess.run(['/tmp/band',str(250+8*n)],input=s,capture_output=True,text=True).stdout.strip().split("\n"); inc=np.zeros((2*n,2*n+3,4))
    for e,l in zip(E,o[:-1]): _,_,_,i,j,si,sj=e; inc[min(i,i+si),(2*j+sj)//2]-=si*np.array(list(map(float,l.split())))
    H=np.cumsum(inc,1); c=dict(L=al(1),R=ga(n),D=de(1),U=be(n+1)); S=lambda x,y:th(g,z-ab[x]+ab[y])/f.Er(x,y); rt=S(c['L'],c['D'])*S(c['R'],c['U'])/(S(c['L'],c['U'])*S(c['R'],c['D'])); m=lambda v:liquid.mean(g,v); res=[]
    logs=[{x:np.log(np.abs(f.E(x,f.c[o_]+f.r[o_]*np.exp(2j*np.pi*np.arange(200)/200)))) for x in ab} for o_ in (0,1)]
    for o_ in (0,1):
        b=max((gap(n,i,j,o_,logs),i,j) for i in range(0,2*n,2) for j in range(1,2*n,2)); _,i,j=b
        res.append((round(float(b[0]),3),(i,j),max(abs(md(H[i,j-1,k]+(m(z-ab[c[a[0]]]+ab[c[a[1]]])-m(z))[o_])) for k,a in enumerate(('LD','LU','RD','RU')))))
    return n,float(o[-1]),rt,res
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,cr,rt,res in ex.map(run,(12,16,20,28,36)): print("n",n,"a_n^2 exact %.6f formula %.6f"%(-cr,-rt),"| facet: gap, face, error",[(a,b,"%.1e"%e) for a,b,e in res],flush=True)
