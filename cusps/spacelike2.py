"""Are the slightly negative values of spacelike.py (genus 2) real? Same z, same points, group words up to length 5 and 7. If truncation noise: the conformality defect (exactly 0 in theory) and the negative values must shrink together."""
import numpy as np, liquid, spacelike
from genus2 import F2,PAR
if __name__=='__main__':
    for Lw in (4,5,6,7):
        g=liquid.G2(); g.f=F2(**dict(PAR,L=Lw)); g.uu=g.f.Aab; g.Y=g.f.Y; g.wt=g.f.w; out=[]
        for z in ((.082,.587),(.645,.015)): r=spacelike.test(g,np.array(z),60,np.random.default_rng(4))[0]; out.append(r[1:3])
        print("word length",Lw,out,flush=True)
