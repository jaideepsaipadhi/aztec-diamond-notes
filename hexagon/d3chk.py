import sys,re,os,subprocess
from concurrent.futures import ProcessPoolExecutor
import pickle; from twonotch import job,s_gen,labelled,w
W='hexs102'; T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; Y=T['Y']
L=[(54,k) for k in (15,16,17)]+[(108,k) for k in (31,32,33)]+[(162,k) for k in (47,48,49)]
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,[(W,N,(k,)*3) for N,k in L]))
    o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+F,cwd='gb',capture_output=True,text=True).stdout; e0=float(re.search(r'e=(\S+)',o)[1])
    for m in re.findall(r'N(\d+)_(\d+)-\S+\.log roll \d+ fourier res (\S+) e (\S+)',o):
        N,k=int(m[0]),int(m[1]); p=1.5*s_gen(T,t,1-k/N)-sum(Y.values())/2; print("N",N,"k",k,"mod",k%3,"err %+.5f"%w(float(m[3])-e0-(N-54)/2-p),"N*err %+.2f"%(N*w(float(m[3])-e0-(N-54)/2-p)),m[2],flush=True)
