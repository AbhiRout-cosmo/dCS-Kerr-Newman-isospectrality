# Coefficient of each jet in the residual cancels identically. Usage: python jet4.py H0_1 H0_2 ... (needs res_jet.pkl).
import sympy as sp, pickle, sys, time
t0=time.time()
res=pickle.load(open('res_jet.pkl','rb'))
js=[sp.Symbol(x) for x in sys.argv[1:]]
allj=[s for s in res.free_symbols if '_' in str(s)]
M=sp.Symbol('M')
for j in js:
    c=res.coeff(j)
    for o in allj: c=c.subs(o,0) if o!=j else c
    c=c.subs(M,1)
    z=sp.cancel(sp.together(c))
    print(j,'coefficient (M=1) ->',z,' %.0fs'%(time.time()-t0),flush=True)
