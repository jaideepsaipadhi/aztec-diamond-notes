import sys
import multiside as M
for i,(l,r) in enumerate(((15,42),(27,27),(36,21))): M.C['q%d'%i]=[('L',1,l,0),('R',0,r,1)]
W=sys.argv[1]; dd='.' if W=='hexw2' else 'gb'
if __name__=='__main__':
    T,_,_=M.labelled(W); t=M.pickle.load(open(W+'_abs.pkl','rb'))['ImB']
    for N in (54,108,162):
        ns=['hex','q0','q1','q2']; F=[M.os.path.abspath('sc2/ms_%s_N%d_%s.log'%(W,N,n)) for n in ns]
        with M.ProcessPoolExecutor(2) as ex: list(ex.map(M.job,[(W,N,n,f) for n,f in zip(ns,F)]))
        o=M.subprocess.run(['python3',M.os.path.abspath('deconv_new.py'),W]+F,cwd=dd,capture_output=True,text=True).stdout
        e=[float(x) for x in M.re.findall(r'fourier res \S+ e (\S+)',o)]
        x=[M.w(e[i+1]-e[0]-M.pred(T,t,54,M.C['q%d'%i])) for i in range(3)]; print(W,"N",N," ".join("%+.5f (N*err %+.2f)"%(v,N*v) for v in x),flush=True)
