# Blind predictions for non-regular hexagons from the closed form; e0 from (54,54,54) only.
import json
from closed_form import model
w=lambda x:(x+.5)%1-.5
def pred(W,a,b,c):
    per=sum((s-54)//3 for s in (a,b,c)); r=[(s-54)%3 for s in (a,b,c)]
    if W=='hexw4': return w(-0.380920+per*.5+(r[0]+r[1]-r[2])/6)      # class: e0=-Re A(Q*), steps 1/6
    return w(-0.14836+per*.5+model(W)(*r))
P={f"{W}_{a}_{b}_{c}":float(pred(W,a,b,c)) for W in ('hexw4','hexw2') for a,b,c in ((46,53,61),(45,54,60))}
print(json.dumps(P,indent=1)); json.dump(P,open('prereg_nonreg.json','w'),indent=1)
