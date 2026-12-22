import numpy as np,json,pickle,itertools,warnings; warnings.filterwarnings('ignore')
from scipy.integrate import quad
from genc import analyse
from tcurve import setup
from steplaw import labelled,e_rel
def imtau(wh,wv):
    c=analyse(wh,wv)['c']; Wm,Pc,lr,Pl,cz=setup(wh,wv); th=(np.arange(2000)+.5)/2000*2*np.pi; tot=0
    for t in th:
        z=np.exp(1j*t); r=sorted(lr(z),key=lambda x:-abs(x)); tot+=sum(1j*z/Pl(z,l) for l in r[:2])
    return abs((c*tot*2*np.pi/2000).imag)
w=lambda x:(x+.5)%1-.5; names=["hexw7"]; log=[]
for seed in range(100,160):
    if len(names)==3: break
    r=np.random.default_rng(seed); wh=np.exp(.5*r.standard_normal((3,3))); wv=np.exp(.5*r.standard_normal((3,3)))
    try: t=imtau(wh,wv)
    except Exception as e: log.append((seed,'curve step failed')); continue
    print(seed,round(t,3),flush=True)
    if not .5<t<.8: log.append((seed,'Im tau %.2f'%t)); continue
    n='hexs%d'%seed; np.save(n+'.npy',np.array([wh,wv]))
    try: T,cyc,err=labelled(n); assert abs(cyc-1)<1e-6 and err<1e-2
    except Exception as e: log.append((seed,'topology/label')); print('  rejected: topology/label',flush=True); continue
    pickle.dump({'ImB':t},open(n+'_abs.pkl','wb')); names.append(n); log.append((seed,'CHOSEN Im tau %.4f'%t))
P={n:{"%d_%d_%d"%s:round(w(e_rel(labelled(n)[0],*s)),6) for s in itertools.product(range(3),repeat=3)} for n in names}
json.dump(dict(log=log,pred=P),open('prereg_steps.json','w'),indent=0); print(names); print(log)
