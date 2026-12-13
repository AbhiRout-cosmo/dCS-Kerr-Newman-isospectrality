# Continued-fraction overlap vs contour rotation angle theta (20-33 deg); App. F. Writes b2_leaver_theta.json (archived in data/convergence/).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np
from cf_gen import run
R3=168/(320*np.pi); R1=72/(320*np.pi)
deg=[20,22,24,25.2,27,29,30.9,33]
res=[]
for d in deg:
    th=np.radians(d)
    _,c3=run(1,0,0.37367169-0.08896231j,theta=th,Wmode='analytic',lT=3)
    _,c1=run(1,0,0.37367169-0.08896231j,theta=th,Wmode='analytic',lT=1)
    res.append((d,th,c3,c1,R3*c3+R1*c1))
    print(f"theta={d:5.1f} deg ({th:.3f} rad): C3={c3:.9f} C1={c1:.9f} tot={R3*c3+R1*c1:.9f}",flush=True)
import json; json.dump([[r[0],r[1],r[2].real,r[2].imag,r[3].real,r[3].imag,r[4].real,r[4].imag] for r in res],open('b2_leaver_theta.json','w'))
ref=[r for r in res if abs(r[0]-27)<0.01][0]
for name,k in [('C3',2),('C1',3),('tot',4)]:
    full=max(abs(r[k]-ref[k])/abs(ref[k]) for r in res)
    narrow=max(abs(r[k]-ref[k])/abs(ref[k]) for r in res if 0.44<=r[1]<=0.54+1e-9)
    print(f"{name}: max rel dev over 20-33 deg = {full:.1e};  over 0.44-0.54 rad = {narrow:.1e}")
