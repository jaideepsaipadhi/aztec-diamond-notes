"""Crossing rule. de = additive + corr.  Corner type B (left frame1, right frame0): corr = max(0, sL - sR)/2.
Type C (right frame0, left frame2): crossing when sR > sL+1, corr = -max(0, sR - sL - 1)/2."""
import multiside as M,json,sys
W='hexs102'; Bc=[(10,46),(6,40),(20,48),(6,50),(10,20)]; Cc=[(6,48),(12,46),(4,40),(8,50),(30,20)]   # B:(kL,kR)  C:(kR,kL)
for l,r in Bc: M.C['B%d_%d'%(l,r)]=[('L',1,l,0),('R',0,r,1)]
for r,l in Cc: M.C['C%d_%d'%(r,l)]=[('R',0,r,0),('L',2,l,1)]
NS=['B%d_%d'%c for c in Bc]+['C%d_%d'%c for c in Cc]
if __name__=='__main__':
    if sys.argv[1]=='pre':
        T,_,_=M.labelled(W); t=M.pickle.load(open(W+'_abs.pkl','rb'))['ImB']; T1=M.rotT(T); T2=M.rotT(T1); P={}
        for l,r in Bc: g=M.s_gen(T1,t,1-l/54)-M.s_gen(T,t,1-r/54); a=M.pred(T,t,54,M.C['B%d_%d'%(l,r)]); P['B%d_%d'%(l,r)]=dict(additive=a,corr=round(max(0,g)/2,5),gap=round(g,4))
        for r,l in Cc: g=M.s_gen(T,t,1-r/54)-M.s_gen(T2,t,1-l/54)-1; a=M.pred(T,t,54,M.C['C%d_%d'%(r,l)]); P['C%d_%d'%(r,l)]=dict(additive=a,corr=round(-max(0,g)/2,5),gap=round(g,4))
        json.dump(P,open('prereg_cross.json','w'),indent=0); print({k:(v['corr'],v['gap']) for k,v in P.items()}); sys.exit()
    P=json.load(open('prereg_cross.json')); E={}
    for N in (54,108):
        F=[M.os.path.abspath('sc2/mx_%s_N%d_%s.log'%(W,N,n)) for n in ['hex']+NS]
        with M.ProcessPoolExecutor(2) as ex: list(ex.map(M.job,[(W,N,n,f) for n,f in zip(['hex']+NS,F)]))
        o=M.subprocess.run(['python3',M.os.path.abspath('deconv_new.py'),W]+F,cwd='gb',capture_output=True,text=True).stdout
        e=[float(x) for x in M.re.findall(r'fourier res \S+ e (\S+)',o)]; E[N]=[M.w(e[i+1]-e[0]-P[n]['additive']) for i,n in enumerate(NS)]
    for i,n in enumerate(NS): print("%-6s gap %+.4f corr predicted %+.5f | measured minus additive: N54 %+.5f N108 %+.5f extrap %+.5f"%(n,P[n]['gap'],P[n]['corr'],E[54][i],E[108][i],2*E[108][i]-E[54][i]),flush=True)
