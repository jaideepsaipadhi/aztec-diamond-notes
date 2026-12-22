import numpy as np
from concurrent.futures import ProcessPoolExecutor
import dents_hex as D
def f(a): return D.job(a)
if __name__=='__main__':
    l=1.; J=[(.45,t,N,l) for t in (.05,.25,.45) for N in (4,6,8,9)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(f,J)))
    for t in (.05,.25,.45):
        worst={N:0 for N in (4,6,8,9)}; none={N:0 for N in (4,6,8,9)}
        for q in range(8):
            for N in (4,6,8,9):
                r=R[.45,t,N,l][q]; worst[N]=max(worst[N],abs(r[4])); x=np.log(r[2]); none[N]=max(none[N],abs((x+l/2)%l-l/2))
        print("tau .45 t",t,"R at N=8, eight pairs:",' '.join('%.3f'%R[.45,t,8,l][q][2] for q in range(8)),"| max |log(exact/theory)| N=4,6,8,9:",' '.join('%.1e'%worst[N] for N in (4,6,8,9)),"| if no shift:",' '.join('%.2f'%none[N] for N in (4,6,8,9)),flush=True)
