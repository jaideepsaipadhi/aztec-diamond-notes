import numpy as np,sys,json,os,re,subprocess,pickle
from concurrent.futures import ProcessPoolExecutor
import region as G
from steplaw import labelled
from gnotch import s_gen
from rot import rotT
w=lambda x:(x+.5)%1-.5
# each notch: (kind, frame, k at N=54, side offset)
C={'alt1':[('R',0,20,0),('R',1,35,0)],'alt2':[('R',0,28,0),('R',1,28,0)],'alt3':[('R',0,41,0),('R',1,12,0)],
   'adjB1':[('L',1,35,0),('R',0,20,1)],'adjB2':[('L',1,28,0),('R',0,28,1)],'adjB3':[('L',1,15,0),('R',0,41,1)],
   'adjC1':[('R',0,20,0),('L',2,35,1)],'adjC2':[('R',0,28,0),('L',2,28,1)],'adjC3':[('R',0,41,0),('L',2,15,1)],
   'three1':[('R',0,28,0),('R',1,28,0),('R',2,28,0)],'three2':[('R',0,40,0),('R',1,20,0),('R',2,30,0)]}
def pred(T0,t,N,c):
    T=[T0,rotT(T0),rotT(rotT(T0))]; e=0
    for kd,r,k,_ in c: k=k*N//54; e+=(s_gen(T[r],t,1-k/N)-T[r]['Y'][0])/2 if kd=='R' else -(s_gen(T[r],t,1-k/N)-T[r]['Y'][2])/2
    return round(w(e),6)
def job(q):
    W,N,name,f=q; wh,wv=np.load(W+'.npy'); R=G.hexa(N)
    for kd,r,k,d in C.get(name,[]): R=(G.right if kd=='R' else G.left)(R,N,k*N//54,r,d)
    np.savetxt(f,np.c_[np.arange(243),G.pmf(G.shift(R),wh,wv,N,N,prec=90*N)])
if __name__=='__main__':
    if sys.argv[1]=='pre':
        P={}
        for W in ('hexw2','hexs102'):
            T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; P[W]={n:pred(T,t,54,c) for n,c in C.items()}
        json.dump(P,open('prereg_multiside.json','w'),indent=0); print('ok'); sys.exit()
    N=int(sys.argv[1]); P=json.load(open('prereg_multiside.json'))
    for W in sys.argv[2:]:
        F={n:os.path.abspath('sc2/ms_%s_N%d_%s.log'%(W,N,n)) for n in ['hex']+list(C)}
        with ProcessPoolExecutor(2) as ex: list(ex.map(job,[(W,N,n,f) for n,f in F.items()]))
        o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+list(F.values()),cwd='.' if W=='hexw2' else 'gb',capture_output=True,text=True).stdout
        R=dict((a,(b,float(c))) for a,b,c in re.findall(r'N\d+_(\w+)\.log roll \d+ fourier res (\S+) e (\S+)',o)); e0=R['hex'][1]
        print(W,"N",N," ".join("%s:%+.4f"%(n,w(R[n][1]-e0-P[W][n])) for n in C)," maxresid",max(float(v[0]) for v in R.values()),flush=True)
