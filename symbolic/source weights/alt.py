# Source in h^{mu nu} field variables (tau lowered with the full O(a) metric) -> Sfull.pkl (~5 min). App. B7.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../..', 'solvers'))
DATA=os.path.join(HERE, '../..', 'data')
import sympy as sp, pickle, sys, numpy as np
import cf_gen as cg
t,r,th,ph=sp.symbols('t r theta phi'); M,w=sp.symbols('M omega'); R0,R1=sp.symbols('R0 R1')
res={}
for lsrc in (3,1):
    src=open('assemble2.py').read().replace("lsrc=int(sys.argv[1])",f"lsrc={lsrc}")
    src=src[:src.index("for full in (True,False):")]
    src+='''
outS={}
for full in (True,False):
    C=out[full]; tau={k:-2*v for k,v in C.items()}
    t_tr=proj(tau[(0,1)],'s'); t_rr=proj(tau[(1,1)],'s'); t_tth=proj(tau[(0,2)],'v'); t_rth=proj(tau[(1,2)],'v')
    t_TF=proj(tau[(2,2)]-tau[(3,3)]/sp.sin(th)**2,'t')
    S=(W['rr']*t_rr+W['TF']*t_TF+W['rth']*t_rth+W['tth']*t_tth+W['dtth']*sp.diff(t_tth,r)+W['tr']*t_tr+W['dtr']*sp.diff(t_tr,r)+W['ddtr']*sp.diff(t_tr,r,2))
    outS[full]=red(S)
'''
    ns={}; exec(src,ns); res[lsrc]=ns['outS']
pickle.dump(res,open('Sfull.pkl','wb'))
print({k:{f:sp.count_ops(v) for f,v in d.items()} for k,d in res.items()})
