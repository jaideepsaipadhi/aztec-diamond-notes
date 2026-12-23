"""PRE-REGISTERED. Genus 2, generic Schottky curve and angles, two gas facets. Convention fixed by the genus-1 runs (delta.out): corner black L ~ angle a, R ~ g, corner white D ~ delta, U ~ beta, and
 Delta^i_{black,white} = -( m_i(z_n - u(black)+u(white)) - m_i(z_n) ) mod Z, m(z) = mean vector of the discrete Gaussian exp(-pi (k+z)^T Y^{-1} (k+z)), z_n=-t+n(u(g)-u(beta)), i = facet.
Success: at both facets the max error over the four corner pairs falls from n=8 to n=20 and is < .02 at n=20; no free sign, no free assignment (integers only)."""
import sys,itertools,numpy as np
sys.path.insert(0,'../crossing')
from genus2 import F2,Kf,PAR,facets
from fock import K
from delta import delta_gas
f=F2(**PAR); fc=facets(f); Yi=np.linalg.inv(f.Y); k=np.array(list(itertools.product(range(-9,10),repeat=2)))
def m(z): v=k+z; w=np.exp(-np.pi*np.einsum('ai,ij,aj->a',v,Yi,v)); return (k*w[:,None]).sum(0)/w.sum()
A=dict(L=f.Aab[0],U=f.Aab[1],R=f.Aab[2],D=f.Aab[3]); md=lambda x:x-round(x); cen=[np.mean(q,0) for q in fc]; print("facet centres",[np.round(c,3) for c in cen],"sizes",[len(q) for q in fc])
for n in (8,12,16,20):
    z=-f.t+n*(f.Aab[2]-f.Aab[1]); faces=[(int(round(2*n*c[0]))//2*2,int(round(2*n*c[1]))//2*2+1) for c in cen]; o=delta_gas(Kf(f),K,n,faces); e=[0,0]; row=[[],[]]
    for (kk,face),v in o.items():
        for i in (0,1):
            if face==faces[i]: p=-(m(z-(A[kk[0]]-A[kk[1]]))-m(z))[i]; e[i]=max(e[i],abs(md(v-p))); row[i].append((round(v,4),round(p,4)))
    print("n",n,"faces",faces,"max error facet 1: %.1e, facet 2: %.1e"%tuple(e),"| (Delta, prediction):",row,flush=True)
