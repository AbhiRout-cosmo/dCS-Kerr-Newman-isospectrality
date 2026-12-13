# Direct two- and three-field eigenvalue solves of the truncated coupled system vs bookkeeping coupling g (Table VIII). Usage: python direct_eigenvalues.py theta S N.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, json, scipy.sparse as sps, scipy.sparse.linalg as spl, sys
from cs import *
f=lambda z:"%.8f%+.8fi"%(z.real,z.imag)
th,S,N=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3])
G=Grid(th,S,N); r=G.r
o,H=cores(G); om=o['om']; I=sps.eye(N)
BZ=(G.Lap-sps.diags(Vz(r))).tocsc()
B={l:(G.Lap-sps.diags(Vsc(r,l))).tocsc() for l in (3,1)}
OP={l:ops(G,om,l) for l in (3,1)}
def solve(chans,g):
    blocks=[[BZ]+[-g*OP[l][0] for l in chans]]
    for i,l in enumerate(chans):
        row=[-g*OP[l][2]*OP[l][1]]+[None]*len(chans); row[1+i]=B[l]; blocks.append(row)
    A=sps.bmat(blocks).tocsc()
    vals,vecs=spl.eigs(A,k=6,sigma=-om**2)
    fr=np.array([np.linalg.norm(v[:N])/np.linalg.norm(v) for v in vecs.T])
    cand=[(abs(-vals[k]-om**2),k) for k in range(len(vals)) if fr[k]>0.6]
    k=min(cand)[1]; return -vals[k]-om**2, fr[k]
gs=[0.04,0.06,0.08,0.11,0.14,0.18]
out={'th':th,'S':S,'N':N,'om0':[om.real,om.imag]}
for name,chans in [('l3',[3]),('l1',[1]),('three',[3,1])]:
    d=[]; 
    for g in gs:
        dw2,fr=solve(chans,g); d.append(dw2)
    d=np.array(d); gg=np.array(gs)
    m=np.isin(gg,[0.04,0.08,0.14]); A=np.vstack([gg[m]**2,gg[m]**4]).T
    c,c4=np.linalg.lstsq(A,d[m],rcond=None)[0]
    cpert=2*om*sum(OPS[l][3]*o[l] for l in chans)
    out[name]=dict(g=gs,dw2=[[x.real,x.imag] for x in d],c=[c.real,c.imag],c4=[c4.real,c4.imag],cpert=[cpert.real,cpert.imag])
    print(f"{name}: c_direct={f(c)} c_pert={f(cpert)} rel={abs(c-cpert)/abs(cpert):.1e} | c4={f(c4)}")
    for g,x in zip(gs,d): print(f"    g={g}: d(w^2)={f(x)}  resid/g^4={f((x-cpert*g*g)/g**4)}")
    if name!='three':
        l=chans[0]; print(f"    channel core direct C={f(c/(2*om*OPS[l][3]))} overlap C={f(o[l])}")
    else: print(f"    total direct={f(c/(2*om))}  overlap sum={f(o['tot'])}")
json.dump(out,open(f'direct_{th}_{int(S)}_{N}.json','w'),indent=1)
