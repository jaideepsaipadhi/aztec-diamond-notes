import numpy as np
def pos(L):
    s=np.sign(np.r_[L[1:],L[0]]-L); k=[i for i in range(len(L)) if s[i-1]!=s[i]]; return [i for i in k if s[i-1]>0],[i for i in k if s[i-1]<0]
