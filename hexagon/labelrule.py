import numpy as np,pickle,itertools
lab={'hexw2':{'Y':[8,1,0],'X':[2,4,3],'K':[7,6,5]},   # index of tentacle for label 0,1,2
     'hexw': {'Y':[0,1,8],'X':[2,3,4],'K':[7,5,6]}}
L={f:pickle.load(open(f+'_abs.pkl','rb'))['L'][0] for f in lab}
inc={'hexw2':{'a':[0.1101,0.2294,0.1605],'b':[0.1867,0.0892,0.2241],'c':[-0.1570,-0.1818,-0.1612]},
     'hexw':{'a':[0.1099,0.2023],'b':[0.2020,0.1230],'c':[-0.0714,-0.1744]}}
w=lambda x:(x+.5)%1-.5
def pred(f,r,rule):
    F,G,sg,oF,oG,dF,dG,h=rule
    return sg*(L[f][lab[f][F][(oF+dF*r)%3]]-L[f][lab[f][G][(oG+dG*r)%3]])/2+h/2
rules=[(F,G,sg,oF,oG,dF,dG,h) for F,G in itertools.permutations('XYK',2) for sg in(1,-1) for oF in range(3) for oG in range(3) for dF in(1,-1) for dG in(1,-1) for h in(0,1)]
for s in 'abc':
    res=[]
    for ru in rules:
        e2=[w(pred('hexw2',r,ru)-inc['hexw2'][s][r]) for r in range(3)]
        e1=[w(pred('hexw',r,ru)-inc['hexw'][s][r]) for r in range(2)]
        res.append((np.sqrt(np.mean(np.square(e2))),np.sqrt(np.mean(np.square(e1))),ru))
    res.sort(key=lambda t:t[0])
    print(s,"top by hexw2 fit -> hexw blind:",[(round(a,4),round(b,4),r) for a,b,r in res[:4]])
    res.sort(key=lambda t:np.hypot(t[0],t[1])); print("  best joint:",[(round(a,4),round(b,4),r) for a,b,r in res[:3]])
