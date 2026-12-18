"""Odd sizes: does a different translation ex = (n-1+α, -1+β) make e(n+6)-e(n) = -v6 for all odd residues?"""
import numpy as np, sys
sys.argv=['x']
import bn23_fock as F
Em={1:(0.94682246,0.33804676),3:(0.66667257,0.88714954),5:(0.97069012,0.36259535),7:(0.58548099,0.80513408),9:(0.07695937,0.47119373),11:(0.60914467,0.82900679),
    0:(0.9531322,0.16668194),2:(0.3127359,0.697653),4:(0.97728944,0.18995633),6:(0.41732605,0.80057611),8:(0.89484202,0.1094404),10:(0.44126267,0.82420173)}
v6=np.array([0.02313,0.02307]); wrap=lambda x:(x+.5)%1-.5
fock=lambda ex,u0=0,v0=6: -(F.L@F.path(u0,v0,-ex[0],-ex[1]))
def err(rs,al,be):
    ea={r:np.array(Em[r])-fock((96+r-1+al,-1+be)) for r in rs+[x+6 for x in rs]}
    return np.sqrt(np.mean([wrap(ea[r+6]-ea[r]-v6)**2 for r in rs]))
print("even, α=β=0:",round(err([0,2,4],0,0),4))
res=sorted((err([1,3,5],a,b),a,b) for a in range(-3,4) for b in range(-3,4))
print("odd best:",[(round(e,4),a,b) for e,a,b in res[:6]])
