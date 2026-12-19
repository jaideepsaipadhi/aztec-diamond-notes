import numpy as np,pickle
w=lambda x:(x+.5)%1-.5
LAB={'hexw2':{'Y':[8,1,0],'X':[2,4,3],'K':[7,6,5]},'hexw':{'Y':[0,1,8],'X':[2,3,4],'K':[7,5,6]}}
def model(W):
    lab=LAB[W]; L=pickle.load(open(W+'_abs.pkl','rb'))['L'][0]
    def A(F,r):
        i=lab[F][r%3]; return L[i]/2+(0.5 if i==8 else 0)
    def e_rel(a,b,c):   # a,b,c counted from a multiple of 3
        s=sum(A('X',j)-A('Y',j) for j in range(c))
        s+=sum(0.5+A('K',-i)-A('Y',i+c) for i in range(a))
        s+=sum(A('X',i+c)-A('K',i+1) for i in range(b))
        return s
    return e_rel
if __name__=='__main__':
    for W in ('hexw2','hexw'):
        es={k:v[0] for k,v in pickle.load(open('deconv_%s.pkl'%W,'rb')).items()}
        m=model(W); d={k:w(es[k]-m(k[0]-54,k[1]-54,k[2]-54)) for k in es}
        e0=np.angle(np.mean(np.exp(2j*np.pi*np.array(list(d.values())))))/(2*np.pi)
        err=[w(v-e0) for v in d.values()]
        print(W,"runs",len(es),"e0 = %.5f"%e0,"max err %.1e rms %.1e"%(max(map(abs,err)),np.sqrt(np.mean(np.square(err)))))
