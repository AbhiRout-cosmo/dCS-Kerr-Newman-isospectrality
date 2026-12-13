# H0 jet coefficient with M symbolic (needs res_jet.pkl).
import sympy as sp, pickle, time
from collections import defaultdict
t0=time.time()
res=pickle.load(open('res_jet.pkl','rb')); M=sp.Symbol('M')
j=sp.Symbol('H0_0'); allj=[s for s in res.free_symbols if '_' in str(s)]
c=res.coeff(j)
for o in allj:
    if o!=j: c=c.subs(o,0)
c=sp.expand(c.subs(M,1)); print('terms',len(c.args),flush=True)
mx=defaultdict(int)
for term in c.args:
    for fac,p in sp.factor_list(sp.denom(sp.cancel(term)))[1]: mx[fac]=max(mx[fac],p)
D=sp.Mul(*[f**p for f,p in mx.items()]); print('denominator',dict(mx),flush=True)
num=sp.expand(sum(sp.cancel(term*D) for term in c.args))
print('H0_0 numerator after clearing denominators ->',num,' %.0fs'%(time.time()-t0))
