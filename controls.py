from copy import deepcopy
from verify import *
rows=load('current.json')
bad=[None,rows[:-1],rows+[rows[0]],rows[::-1]]
for j in range(4):
    for t in [True,0,'1',[]]:
        a=deepcopy(rows);a[0][j]=t;bad.append(a)
for j in [2,3]:
    for i in range(len(rows[0][j])):
        a=deepcopy(rows);a[0][j][i]+=1;bad.append(a)
a=deepcopy(rows);a[0][2].append(0);bad.append(a)
a=deepcopy(rows);a[0][3][0]=False;bad.append(a)
for x in bad:
    try:check(x,False)
    except ValueError:continue
    raise RuntimeError('bad file accepted')
print(len(bad),'altered records or files rejected')
