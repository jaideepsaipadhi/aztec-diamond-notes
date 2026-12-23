"""j* -> infinity with j*/N -> 0 allowed: centre error * j* * (q/2) should stay bounded (GUE value: 1/12 = .083 at nu -> 0), curvature error * j*^2 bounded."""
import sys; import matching as Mt, mpmath as mp
from g2pred import full
from pinch import crit
LG=lambda x:mp.log(mp.barnesg(x+1))
tau=.4
for spec in sys.argv[1:] or ():
    pass
import itertools
for a,n in (((12,12,8),64),((24,24,16),64),((24,24,18),64),((40,40,30),96),((40,40,29),96),((64,64,49),128),((64,64,48),128),((100,100,78),160)):
    try: r=full(tau,a)
    except Exception as e: print(a,"no two-gas data",str(e)[:40]); continue
    js=2*r['H']-(a[0]+a[2]-a[1]); jm=max(8,int(js+7)); W=Mt.Wj(a,tau,.2,jm,n); lw=[mp.mpf(str(x.log().mid().str(40,radius=False))) for x in W]; k0=max(1,min(int(round(js))-3,jm-6)); xs=range(k0,k0+7); Y=[lw[x]-LG(x) for x in xs]; P=lambda t:sum(Y[i]*mp.fprod((t-xs[m])/mp.mpf(xs[i]-xs[m]) for m in range(7) if m!=i) for i in range(7)); g=lambda t:P(t)+LG(t); d1=mp.diff(g,js); d2=mp.diff(g,js,2); ce=-d1/d2
    print("tau",tau,"a",a,"F(th) %.1f"%crit(a,tau)[1],"j* %.3f, j*/N %.3f"%(js,js/a[0]),"| centre error %.1e, times j* q/2: %.4f"%(ce,ce*js*r['q']/2),"| curvature error %.1e, times j*^2: %.3f"%(-d2-r['q']/2,(-d2-r['q']/2)*js**2),flush=True)
