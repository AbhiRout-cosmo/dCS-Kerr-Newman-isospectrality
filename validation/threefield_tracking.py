# Three-field (and two-field) tracking diagnostics: polar fraction, eigenvalue gap, g^6 fit stability
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl, json
from cs import *
th,S,N=0.5,36,3040
G=Grid(th,S,N); r=G.r; o,H=cores(G); om=o['om']
BZ=(G.Lap-sps.diags(Vz(r))).tocsc(); B={l:(G.Lap-sps.diags(Vsc(r,l))).tocsc() for l in (3,1)}
OP={l:ops(G,om,l) for l in (3,1)}
def solve(chans,g):
    blocks=[[BZ]+[-g*OP[l][0] for l in chans]]
    for i,l in enumerate(chans):
        row=[-g*OP[l][2]*OP[l][1]]+[None]*len(chans); row[1+i]=B[l]; blocks.append(row)
    A=sps.bmat(blocks).tocsc(); vals,vecs=spl.eigs(A,k=8,sigma=-om**2)
    w2=-vals; fr=np.array([np.linalg.norm(v[:N])/np.linalg.norm(v) for v in vecs.T])
    order=np.argsort(abs(w2-om**2)); k=order[0]
    gap=min(abs(w2[j]-w2[k]) for j in order[1:])
    # fraction in each scalar block
    v=vecs[:,k]; parts=[np.linalg.norm(v[N*(i+1):N*(i+2)])/np.linalg.norm(v) for i in range(len(chans))]
    return w2[k]-om**2, fr[k], gap, parts
out={}
for g in [0.04,0.06,0.08,0.11,0.14,0.18]:
    d,fr,gap,parts=solve([3,1],g); out[g]=(d,fr,gap,parts)
    print(f"g={g}: d(w2)={d:.10e} polar fraction={fr:.6f} scalar fractions(l3,l1)={parts[0]:.2e},{parts[1]:.2e} gap to next eigenvalue={gap:.3f}")
g=np.array(list(out)); w=np.array([out[x][0] for x in g])
for terms in (2,3):
    for gmax in (0.08,0.14,0.18):
        m=g<=gmax+1e-9
        if m.sum()<terms: continue
        A=np.vstack([g[m]**(2*j+2) for j in range(terms)]).T; c=np.linalg.lstsq(A,w[m],rcond=None)[0]
        res=np.max(abs(A@c-w[m])); print(f"terms={terms} g<={gmax}: c={c[0]:.9f} max resid={res:.1e}")
