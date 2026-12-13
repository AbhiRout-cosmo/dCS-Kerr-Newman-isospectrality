# Scaling-angle scan of the complex-scaling cores, corrected and principal-branch (pre-correction) versions (Fig. 6). Writes theta_scan_{fixed,old}.json.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, json
from cs import *
f=lambda z:"%.6f%+.6fi"%(z.real,z.imag)
res=[]
for th in [0.30,0.35,0.40,0.44,0.47,0.50,0.53,0.56,0.60]:
    G=Grid(th,36,1520); o,_=cores(G)
    res.append(dict(th=th,C3=[o[3].real,o[3].imag],C1=[o[1].real,o[1].imag],tot=[o['tot'].real,o['tot'].imag],om=[o['om'].real,o['om'].imag]))
    print(f"th={th:.2f} om={f(o['om'])} C3={f(o[3])} C1={f(o[1])} tot={f(o['tot'])}",flush=True)
json.dump(res,open('theta_scan_fixed.json','w'),indent=1)
# old (wrong-sheet) scan for the figure overlay/record
old=[]
for th in [0.40,0.44,0.47,0.50,0.53,0.56,0.60]:
    G=Grid(th,36,1520,2,'newton_principal'); o,_=cores(G)
    old.append(dict(th=th,C3=[o[3].real,o[3].imag],C1=[o[1].real,o[1].imag],tot=[o['tot'].real,o['tot'].imag]))
    print(f"OLD th={th:.2f} C3={f(o[3])} C1={f(o[1])} tot={f(o['tot'])}",flush=True)
json.dump(old,open('theta_scan_old.json','w'),indent=1)
