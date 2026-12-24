"""Urban renewal on the genus 1 Fock weights with angles 0,1/4,1/2,3/4: a step adds 1/2 to t at the active faces and changes nothing at the others. So two steps = t -> t+1/2, four steps = identity."""
import sys; sys.path.insert(0,'../code')
import numpy as np
from gpu_shuffle import creation_probabilities
from aztec_macro import T4
def P(t,b,n):
    WU=[[1/(T4(x,y,t,b)*T4(x,y-1,t,b)) for y in range(4)] for x in range(4)]; WV=[[1/(T4(x,y,t,b)*T4(x-1,y,t,b)) for y in range(4)] for x in range(4)]; return creation_probabilities(n,WU,WV)
for b in (.3,.6):
    for t in (.07,.31):
        A,B=P(t,b,40),P(t+.5,b,40)
        print("b",b,"t",t,"| p_38(t)=p_38 of size 38 with t+1/2: %.1e"%abs(A[38]-P(t+.5,b,38)[38]).max(),"| without the shift: %.1e"%abs(A[38]-P(t,b,38)[38]).max(),"| p_36: %.1e"%abs(A[36]-P(t,b,36)[36]).max())
