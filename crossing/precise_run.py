from precise_core import *
ns=(16,32,48,64,96); pairs=[(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]; S=.7
if __name__=='__main__':
    V=pickle.load(open('/tmp/precise.pkl','rb'))[0]; Q=[(k,n,S,c,1,220) for n in ns for k in PR for c in pairs]
    with ProcessPoolExecutor(2) as ex: I=dict(zip([(q[0],q[1],q[3]) for q in Q],ex.map(integral,Q)))
    ctx.prec=250
    for k in PR:
        h=H(PR[k])
        for i,c in enumerate(pairs):
            o=[]
            for n in ns:
                R=arb(V[k,n,S][i])/arb(V[k,n,0][i]); z=-h.t+n*(h.A[2]-h.A[1]); z=z-round(float(z)); D=lambda s:sum(((-h.pi*(q+z)**2/h.T+arb(s)*q).exp() for q in range(-12,13)),arb(0)); pr=arb(I[k,n,c])/(D(-S)/D(0)); o.append(min(abs(float(R/(pr*(arb(S)*q).exp())-1)) for q in range(-3,4)))
            print(k,c,"relative error, n=16,32,48,64,96:",' '.join('%.1e'%x for x in o),"| -log/n",' '.join('%.3f'%(-np.log(x)/n) for x,n in zip(o,ns)),flush=True)
