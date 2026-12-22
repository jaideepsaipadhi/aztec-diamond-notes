import re,os,subprocess,pickle
from concurrent.futures import ProcessPoolExecutor
from leftright import job,w,labelled,s_gen
W='hexw2'; T,_,_=labelled(W); Y=T['Y']; L=[(54,k) for k in (27,28,29)]+[(108,k) for k in (54,55,56)]+[(162,k) for k in (81,82,83)]
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,[(W,N,k,k) for N,k in L]))
    o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+F,capture_output=True,text=True).stdout; e0=float(re.search(r'e=(\S+)',o)[1])
    for m in re.findall(r'N(\d+)_(\d+)_\d+\.log roll \d+ fourier res (\S+) e (\S+)',o):
        N,k=int(m[0]),int(m[1]); x=w(float(m[3])-e0-(N-54)/2-(Y[2]-Y[0])/2); print("N",N,"k",k,"mod",k%3,"err %+.5f N*err %+.2f"%(x,N*x),m[2],flush=True)
