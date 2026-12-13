# Angle scan of C3, C1 at integration length S and grid Ng (Fig. 5). Usage: python convergence_scan.py S Ng (paper: S = 60 and 120).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, json, sys
from cf_gen import run
S=int(sys.argv[1]); Ng=int(sys.argv[2])
out=[]
for d in [14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33]:
    th=np.radians(d)
    try:
        _,c3=run(1,0,0.37367169-0.08896231j,theta=th,S=S,Ng=Ng,Wmode='analytic',lT=3)
        _,c1=run(1,0,0.37367169-0.08896231j,theta=th,S=S,Ng=Ng,Wmode='analytic',lT=1)
    except Exception as e:
        print(d,'fail',e,flush=True); continue
    out.append([d,c3.real,c3.imag,c1.real,c1.imag]); print(d,c3,c1,flush=True)
    json.dump(out,open(f'fig7_S{S}.json','w'))
