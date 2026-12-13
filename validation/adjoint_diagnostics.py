# Discrete bilinear adjoint identity and trial-function defects in the complex-scaling implementation (Table X). Writes adjoint_diagnostics.json.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl, json
from cs import *
def diag(th,S,N,mode):
    G=Grid(th,S,N,2,mode); s=G.s; o,H=cores(G); om=o['om']; Dh,Da,_=ops(G,om,3); Dt=Dh.T.tocsc()
    A=(G.Lap+om**2*sps.eye(N)-sps.diags(Vsc(G.r,3))).tocsc(); Th=spl.spsolve(A,Da@H)
    lhs=G.pair(H,Dh@Th); dpair=abs(lhs-G.pair(Da@H,Th))/abs(lhs)
    # trial functions (smooth, decaying, independent of the QNM problem)
    u=np.exp(-((s+4)/3)**2)*(1+0.3j*s); v=np.exp(-((s-1)/4)**2)*np.cos(0.7*s)
    dtr=abs(G.pair(u,Dh@v)-G.pair(Da@u,v))/abs(G.pair(u,Dh@v))
    # interior vs boundary: split defect integrand
    integ=u*(Dh@v)-(Da@u)*v; inner=np.abs(s)<S-3
    dop=np.linalg.norm((Da-Dt)@H)/np.linalg.norm(Da@H)
    return dict(dpair=dpair,dtrial=dtr,dop=dop,bnd=abs(G.w*integ[~inner].sum())/abs(G.pair(u,Dh@v)))
rows=[]
for mode in ['newton_principal','ode']:
    for th,S,N in [(0.5,36,760),(0.5,36,1520),(0.5,36,3040),(0.5,48,2028),(0.44,36,1520),(0.56,36,1520)]:
        d=diag(th,S,N,mode); d.update(mode=mode,th=th,S=S,N=N); rows.append(d)
        print(f"{mode[:6]} th={th} S={S} N={N}: pair-defect={d['dpair']:.1e} trial-defect={d['dtrial']:.1e} boundary-part={d['bnd']:.1e} |(Dadj-Dsharp)H|/|DadjH|={d['dop']:.1e}",flush=True)
json.dump(rows,open('adjoint_diagnostics.json','w'),indent=1)
