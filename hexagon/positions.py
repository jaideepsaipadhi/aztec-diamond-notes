import numpy as np
from unb import trace
def positions(W):
    wh,wv=np.load(W+'.npy'); d,A=trace(wh,wv); I=[a['I'] for a in A]
    seq=[(15,+1,None),(18,+1,'Pinf'),(0,+1,None),(1,-1,'Pinf'),(17,-1,None),(16,+1,'Pinf'),(2,+1,None),(3,+1,'P1'),(4,+1,'P1'),(5,+1,'P1'),
         (6,+1,None),(7,+1,'P0'),(10,+1,None),(11,-1,'P0'),(8,-1,None),(9,+1,'P0'),(12,+1,None),(13,+1,None),(14,+1,'R1')]
    pos=0; out={'Pinf':[],'P1':[],'P0':[]}
    for i,s,tag in seq:
        pos+=s*I[i]
        if tag in out: out[tag].append(pos)
        if tag=='R1': out['cycle']=pos
    return d,out
if __name__=='__main__':
    for W in ('hexw2','hexw'):
        d,o=positions(W); print(W,"cycle",round(o['cycle'],9),{k:np.round(v,6) for k,v in o.items() if k!='cycle'})
