# Off-shell Zerilli-Moncrief residual with independent jets of (H0,H1,H2,K) -> res_jet.pkl (App. C).
import sympy as sp, pickle, time
t0=time.time()
t,r,th,ph=sp.symbols('t r theta phi'); M,w,L=sp.symbols('M omega L'); y,yp=sp.symbols('y yp')
G=pickle.load(open('GY.pkl','rb'))
H={n:sp.Function(n)(r) for n in ('H0','H1','H2','K')}
cs,sn=sp.Rational(3,5),sp.Rational(4,5)
def at(e):
    e=sp.expand_trig(e.subs(t,0).subs(th,sp.atan(sp.Rational(4,3))))
    assert not e.has(th), 'theta left'
    return e
def coef(e,yv,ypv): return sp.expand(at(e).subs({y:yv,yp:ypv}))
A={}
for k,nm in [((0,1),'tr'),((1,1),'rr'),((0,2),'tth'),((1,2),'rth')]:
    on, off = (coef(G[k],1,0),coef(G[k],0,1)) if nm in ('tr','rr') else (coef(G[k],0,1),coef(G[k],1,0))
    A[nm]=on; assert sp.simplify(off)==0, ('cross term',nm)
TF=G[(2,2)]-G[(3,3)]/sp.sin(th)**2
TFy=coef(TF,1,0); TFyp=coef(TF,0,1); cot=cs/sn
XT=sp.expand(TFyp/cot)
assert sp.simplify(TFy-XT*L/2)==0, 'TF not proportional to T_l'
print('components extracted %.0fs'%(time.time()-t0),flush=True)
n=(L-2)/2; f=1-2*M/r; I=sp.I
psi=r/(n+1)*(H['K']+(r-2*M)/(n*r+3*M)*(H['H2']-r*sp.diff(H['K'],r)))
VZ=f*(2*n**2*(n+1)*r**3+6*n**2*M*r**2+18*n*M**2*r+18*M**3)/(r**3*(n*r+3*M)**2)
LHS=f*sp.diff(f*sp.diff(psi,r),r)+(w**2-VZ)*psi
W=dict(rr=(r-2*M)**2/(n*r+3*M), TF=(r-2*M)/r**2, rth=2*(r-2*M)**2/(r*(n*r+3*M)),
 dtth=-2*I*(r-2*M)**2/(w*r*(n*r+3*M)), ddtr=I*(r-2*M)**3/(w*(n+1)*(n*r+3*M)),
 tr=I*(r-2*M)*(12*M**3+2*M**2*n*r-30*M**2*r+2*M*n**2*r**2-4*M*n*r**2+3*M*w**2*r**4+12*M*r**2-2*n**2*r**3+n*w**2*r**5)/(w*r**2*(n+1)*(n*r+3*M)**2),
 dtr=-I*(r-2*M)**2*(18*M**2+5*M*n*r-15*M*r+n**2*r**2-3*n*r**2)/(w*r*(n+1)*(n*r+3*M)**2),
 tth=2*I*(r-2*M)*(6*M**2+M*n*r-3*M*r+n**2*r**2+n*r**2)/(w*r**2*(n*r+3*M)**2))
S=(W['rr']*A['rr']+W['TF']*XT+W['rth']*A['rth']+W['tth']*A['tth']+W['dtth']*sp.diff(A['tth'],r)
   +W['tr']*A['tr']+W['dtr']*sp.diff(A['tr'],r)+W['ddtr']*sp.diff(A['tr'],r,2))
res=LHS-S
# jet variables
jets={}
for nm,h in H.items():
    for k in range(5,-1,-1):
        d=sp.diff(h,r,k) if k else h
        s=sp.Symbol(f'{nm}_{k}'); jets[s]=d
res=res.subs({d:s for s,d in sorted(jets.items(),key=lambda kv:-len(str(kv[1])))})
for s,d in sorted(jets.items(),key=lambda kv:-len(str(kv[1]))): res=res.subs(d,s)
res=sp.expand(res)
assert not any(res.has(h) for h in H.values()), 'functions left'
print('residual expanded %.0fs, %d terms'%(time.time()-t0,len(res.args)),flush=True)

pickle.dump(res,open('res_jet.pkl','wb'))
from collections import defaultdict
mx=defaultdict(int)
for term in res.args:
    d=sp.denom(sp.cancel(term))
    for fac,p in sp.factor_list(d)[1]:
        mx[fac]=max(mx[fac],p)
D=sp.Mul(*[f**p for f,p in mx.items()])
print('common denominator factors:',dict(mx),flush=True)
num=sp.expand(res*D)
print('numerator expanded %.0fs; terms: %d'%(time.time()-t0, len(num.args) if num!=0 else 0),flush=True)
print('RESIDUAL NUMERATOR == 0 :', num==0)
if num!=0:
    js=[s for s in jets]; P=sp.Poly(num,*js); print({str(m):sp.factor(c) for m,c in zip(P.monoms(),P.coeffs())})
