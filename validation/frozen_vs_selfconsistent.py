# A5: omega-dependent coupling vs frozen-omega coupling in the direct three-field solve
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl, json, sys
from cs import *
th,S,N=0.5,36,int(sys.argv[1]) if len(sys.argv)>1 else 1520
G=Grid(th,S,N); r=G.r; o,H=cores(G); om0=o['om']
BZ=(G.Lap-sps.diags(Vz(r))).tocsc(); B={l:(G.Lap-sps.diags(Vsc(r,l))).tocsc() for l in (3,1)}
def solve(g,omc,target):
    OP={l:ops(G,omc,l) for l in (3,1)}; chans=[3,1]
    blocks=[[BZ]+[-g*OP[l][0] for l in chans]]
    for i,l in enumerate(chans):
        row=[-g*OP[l][2]*OP[l][1]]+[None]*2; row[1+i]=B[l]; blocks.append(row)
    A=sps.bmat(blocks).tocsc(); vals,vecs=spl.eigs(A,k=6,sigma=-target**2)
    w2=-vals; k=np.argmin(abs(w2-target**2)); return np.sqrt(w2[k]) if np.sqrt(w2[k]).real>0 else -np.sqrt(w2[k])
res=[]
for g in [0.04,0.06,0.08,0.11,0.14,0.18,0.25]:
    wf=solve(g,om0,om0)                       # frozen at omega_0
    w=wf
    for it in range(30):                      # self-consistent: couplings at the eigenvalue itself
        wn=solve(g,w,w)
        if abs(wn-w)<1e-14: w=wn; break
        w=wn
    d=w**2-wf**2
    res.append([g,(wf**2-om0**2).real,(wf**2-om0**2).imag,(w**2-om0**2).real,(w**2-om0**2).imag,d.real,d.imag,it])
    print(f"g={g}: d(w^2)_frozen={wf**2-om0**2:.10e}  d(w^2)_selfcons={w**2-om0**2:.10e}  diff={d:.3e}  diff/g^4={d/g**4:.4e} (iters {it})",flush=True)
json.dump(dict(om0=[om0.real,om0.imag],theta=th,S=S,N=N,rows=res),open(f'a5_N{N}.json','w'),indent=1)
g=np.array([x[0] for x in res]); d=np.array([x[5]+1j*x[6] for x in res])
p=np.polyfit(np.log(g[:-1]),np.log(abs(d[:-1])),1); print("fitted power of g in diff:",p[0])
