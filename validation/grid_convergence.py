# Grid convergence and independent fourth-order residuals of the complex-scaling operators (Table XI).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl
from cs import *
for N in [760,1520,3040]:
    G=Grid(0.5,36,N); o,H=cores(G); om=o['om']
    for l in (1,3):
        Dh,Da,Rw=ops(G,om,l); src=Rw*(Da@H)
        A=(G.Lap+om**2*sps.eye(N)-sps.diags(Vsc(G.r,l))).tocsc(); Th=spl.spsolve(A,src)
        mres=np.linalg.norm(A@Th-src)/np.linalg.norm(src)
        G4=Grid(0.5,36,N,order=4); A4=(G4.Lap+om**2*sps.eye(N)-sps.diags(Vsc(G.r,l))).tocsc()
        d=(A4@Th-src)[4:-4]; dres=np.linalg.norm(d)/np.linalg.norm(src[4:-4])
        print(f"N={N} l={l}: matrix residual {mres:.1e}, independent 4th-order differential residual {dres:.1e}")
