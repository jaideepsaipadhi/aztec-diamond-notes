import sys; sys.argv=['x']
exec(open('hextilt.py').read().split("for lam in (.25,.5):")[0].replace("m=N//4","m=MM").replace("v=X.v*np.exp(lam*N*C)","v=X.v*np.exp(lam*C)"))
MM=6
for l in (6.,12.):
    P={N:probs(N,l) for N in range(16,37,4)}
    d=[max(abs(P[N+4][e]-P[N][e]) for e in P[N]) for N in range(16,33,4)]
    print("l",l,"m",MM,"max change N->N+4, N=16..32:",' '.join('%.2e'%x for x in d),"| factor 16->32: %.1f"%(d[0]/d[-1]),flush=True)
