"""REGISTERED before the run. N-dependent field (window half side m = N/4, l = lam N) compared with the SAME field on a larger hexagon (size 3N/2).
Prediction (Prop. tiltdecay, hexagon): K_l^{-1} = Q_N + O(e^{-cN}), so central edge probabilities agree up to an error that decays exponentially in N.
Pass: for lam = .25 and .5 the difference falls by a factor >= 20 from N=12 to N=24."""
import sys; sys.argv=['x']
src=open('hextilt.py').read().split("for lam in (.25,.5):")[0]
src=src.replace("def probs(N,lam,tau=.5,t=.1):","def probs(N,lam,tau=.5,t=.1,M=None,m=None):").replace("X=Hex(Hx(tau,t),(N,)*3); m=N//4;","X=Hex(Hx(tau,t),(M,)*3);").replace("for j in range(3*N):","for j in range(3*M):").replace("v=X.v*np.exp(lam*N*C)","v=X.v*np.exp(lam*C)")
exec(src)
for lam in (.25,.5):
    out=[]
    for N in (12,16,20,24):
        m=N//4; l=lam*N; a=probs(N,l,M=N,m=m); b=probs(N,l,M=3*N//2,m=m)
        out.append(max(abs(a[e]-b[e]) for e in a))
    print("lam",lam,"difference of central edge probabilities, size N vs 3N/2 with the same field, N=12,16,20,24:",' '.join('%.2e'%x for x in out),"| factor %.1f"%(out[0]/out[-1]),flush=True)
