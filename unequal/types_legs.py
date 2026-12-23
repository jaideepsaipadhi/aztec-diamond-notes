"""Type A: a leg from c0 to the inner oval; type B: three legs to the outer oval. Against: does F change sign on O_1 (F normalised by F(c0)=0)?  And: which types occur near the threshold (c0 -> inner oval)?"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from legs import *
def Foval(om2,c0,tau,n=3000,g=None):
    """signed: omega = eta*g with eta zero free on the oval, g real there"""
    f=c0.real; m=600; x=(np.arange(m)+.5)/m; uo=x+1j*tau/2; e=g.t1(uo-f)/g.sq(uo,c0); w=np.real(e/e[np.argmax(abs(e))]); G=lambda u:np.array([np.ones(len(u))]+[np.real(g.L(u-a)-g.L(u-f)) for a in AL]); gc=np.array([1.]+[g.L(c0-a)-g.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,G(uo)@w/m]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    vv=np.linspace(0,1,n)**2; p=c0+1j*(tau/2-c0.imag)*vv; W=np.sqrt(om2(p[1:])+0j); s=np.cumprod(np.concatenate([[1],np.where((W[1:]*np.conj(W[:-1])).real<0,-1,1)])); W=np.concatenate([[0],W*s]); F0=np.real(np.trapezoid(W,p)); X=np.linspace(0,1,n); u=f+X+.5j*tau; e=g.t1(u-f)/g.sq(u,c0); z=np.real(e/e[np.argmax(abs(e))])*(v@G(u)); z*=np.sqrt(abs(om2(u[n//3:n//3+1])[0]))/abs(z[n//3]); z*=np.sign(z[0]*W[-1].real) if abs(W[-1].real)>1e-9 else 1
    return F0+np.concatenate([[0],np.cumsum((z[1:]+z[:-1])/2*(X[1]-X[0]))])
if __name__=="__main__":
    rng=np.random.default_rng(8); T={}
    for _ in range(80):
        tau=rng.uniform(.25,1.2); g=BM(tau); c0=rng.random()+1j*tau/2*rng.uniform(.08,.95); om2,a=omega(g,c0); e=[trace(om2,c0,tau,k)[0] for k in range(3)]; f=Foval(om2,c0,tau,g=g); k=(e.count('inner'),'F changes sign on O_1' if f.max()*f.min()<0 else 'F has one sign on O_1'); T[k]=T.get(k,0)+1
    print("legs to the inner oval / sign of F on O_1:",T)
    print("near the inner oval, Im c0 = (1-eps) tau/2: share of Re c0 in [0,1) of type A, and the type-B intervals")
    for tau in (.3,.6,1.):
        g=BM(tau)
        for eps in (.7,.5,.3,.1,.03,.01):
            X=(np.arange(120)+.5)/120; t=[]
            for x in X: c0=x+1j*tau/2*(1-eps); om2,a=omega(g,c0); f=Foval(om2,c0,tau,g=g); t.append(f.max()*f.min()<0)
            t=np.array(t); B=X[~t]; print("  tau",tau,"eps",eps,"share A %.3f"%t.mean(),"| distance of type B points from the nearest of 0, 1/3, 2/3: max",round(float(max(abs((B*3+.5)%1-.5)/3)),3) if len(B) else "-")
