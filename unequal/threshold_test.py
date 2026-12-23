from threshold import *
red=lambda v:v-round(v); TT=(.1,.27,.4)
SH=[((1,1,1.25),(8,16)),((1,1,1.5),(4,8,12,16)),((1,1,2),(4,8,12)),((1,1,.5),(4,8,12,16)),((1,1.5,2),(4,8,12))]
D=lambda x,tau:2*sum(np.cos(np.pi*n*x)/(n*np.sinh(np.pi*n*tau/2)) for n in range(1,60,2))
tau=float(sys.argv[1]) if len(sys.argv)>1 else TAU
print("RES tau",tau,"closed form rho_c %.4f, bisection %.4f"%(D(0,tau)/abs(D(2/3,tau))-2,rc(Hx(tau,0.),(0,0,1))),flush=True)
C={}
for t in TT: h=Hx(tau,t); C[t]=logdet(h,(17,)*3,(17,)*3,LS)/pred(h,red(zz(t,(17,)*3,(17,)*3)),-1)
for l,Ns in SH:
    g=info(Hx(tau,0.),l)[1]; o=[]
    for N in Ns:
        L=[int(round(N*x)) for x in l]; A=((L[1]+L[2])//2,(L[0]+L[2])//2,(L[0]+L[1])//2); assert sum(L)-L[0]==2*A[0] and L[0]+L[2]==2*A[1] and L[0]+L[1]==2*A[2]; e=0
        for t in TT:
            h=Hx(tau,t); r=logdet(h,A,A,LS)/C[t]/pred(h,red(zz(t,A,A)),-1); e=max(e,min(abs(r/np.exp(m*LS)-1).max() for m in range(-60,61)))
        o.append("N=%d %.1e (e^-gN %.0e)"%(N,e,np.exp(-g*N)))
    v='' if -.1<=g<=.2 else ('PASS' if (g>.2 and e<10*np.exp(-g*N)) or (g<-.1 and e>.01) else 'FAIL'); print("RES tau",tau,l,"g %+.3f |"%g,"; ".join(o),"|",v,flush=True)
