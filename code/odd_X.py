import numpy as np, pickle, itertools
X=np.array([0.0510,0.2471])   # mean |X| from the three odd residues (signs alternate)
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; U=pickle.load(open('abs_allv.pkl','rb'))
wrap=lambda x:(x+.5)%1-.5
cands={}
for i,j in itertools.permutations(range(10),2): cands[f"u(p{i})-u(p{j})"]=-L[:,i]+L[:,j]
for a,b in itertools.permutations(U,2): cands[f"u(D{a})-u(D{b})"]=U[a]-U[b]
for k,v in list(cands.items()): cands["½("+k+")"]=v/2
cands['V']=-L@(2*np.eye(10)[[9,0,1]].sum(0)-3*np.eye(10)[[2,3]].sum(0))
res=sorted(((np.abs(wrap(s*v-X)).max(),k,s) for k,v in cands.items() for s in (1,-1)))
for r in res[:8]: print("%.4f %s sign %d"%r)
print("of",2*len(cands))
