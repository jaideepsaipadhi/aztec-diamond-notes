import multiside as M
W='hexw2'; T,_,_=M.labelled(W); t=M.pickle.load(open(W+'_abs.pkl','rb'))['ImB']; T1=M.rotT(T)
L=[(15,12),(15,24),(15,33),(15,42),(15,48),(6,48),(27,42),(36,42),(45,48)]
for i,(l,r) in enumerate(L): M.C['m%d'%i]=[('L',1,l,0),('R',0,r,1)]
if __name__=='__main__':
    E={}
    for N in (54,108):
        ns=['hex']+['m%d'%i for i in range(len(L))]; F=[M.os.path.abspath('sc2/mm_%s_N%d_%s.log'%(W,N,n)) for n in ns]
        with M.ProcessPoolExecutor(2) as ex: list(ex.map(M.job,[(W,N,n,f) for n,f in zip(ns,F)]))
        o=M.subprocess.run(['python3',M.os.path.abspath('deconv_new.py'),W]+F,capture_output=True,text=True).stdout
        e=[float(x) for x in M.re.findall(r'fourier res \S+ e (\S+)',o)]; E[N]=[M.w(e[i+1]-e[0]-M.pred(T,t,54,M.C['m%d'%i])) for i in range(len(L))]
    for i,(l,r) in enumerate(L):
        sl,sr=M.s_gen(T1,t,1-l/54),M.s_gen(T,t,1-r/54)
        print("dist to shared corner/54: left %2d right %2d | s_left %.4f s_right %.4f gap %+.4f | err54 %+.5f err108 %+.5f  1/N-extrap %+.5f"%(l,54-r,sl,sr,sl-sr,E[54][i],E[108][i],2*E[108][i]-E[54][i]),flush=True)
