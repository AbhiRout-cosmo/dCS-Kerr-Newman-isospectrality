# Even weights act on lower-index dG_ab with no extra factor (needs dG.pkl from lin.py).
import sympy as sp, pickle, mpmath as mp
t,r,th,ph=sp.symbols('t r theta phi'); M,w=sp.symbols('M omega')
F=[sp.Function(n) for n in ('H0','H1','H2','K')]
dG=pickle.load(open('dG.pkl','rb'))
Mv=sp.Rational(1,2); wv=sp.Rational(7,10)+sp.I*sp.Rational(1,5)
fun={'H0':sp.Lambda(r,(1+r)/(r**2+3)),'H2':sp.Lambda(r,(1+r)/(r**2+3)),'H1':sp.Lambda(r,sp.sin(r)/r),'K':sp.Lambda(r,sp.exp(-r/3)*r)}
def sub(e,thv):
    e=e.subs({M:Mv,w:wv,th:thv})
    for n,L in fun.items(): e=e.replace(sp.Function(n),L)
    return e.doit()
th1=sp.Rational(7,10)
P=lambda x:(3*sp.cos(x)**2-1)/2; dP=lambda x:-3*sp.cos(x)*sp.sin(x)
G={'tr':sub(dG[0,1],th1)/P(th1),'rr':sub(dG[1,1],th1)/P(th1),'tth':sub(dG[0,2],th1)/dP(th1),'rth':sub(dG[1,2],th1)/dP(th1),
   'tt':sub(dG[0,0],th1)/P(th1)}
TF=sub(dG[2,2]-dG[3,3]/sp.sin(th)**2,th1)
f=1-2*Mv/r; n=2
H2=fun['H2'](r); Kf=fun['K'](r)
psi=r/(n+1)*(Kf+(r-2*Mv)/(n*r+3*Mv)*(H2-r*sp.diff(Kf,r)))
VZ=f*(2*n**2*(n+1)*r**3+6*n**2*Mv*r**2+18*n*Mv**2*r+18*Mv**3)/(r**3*(n*r+3*Mv)**2)
LHS=f*sp.diff(f*sp.diff(psi,r),r)+(wv**2-VZ)*psi
I=sp.I; Mm=Mv; om=wv
W=dict(rr=(r-2*Mm)**2/(n*r+3*Mm), rth=2*(r-2*Mm)**2/(r*(n*r+3*Mm)), dtth=-2*I*(r-2*Mm)**2/(om*r*(n*r+3*Mm)),
 ddtr=I*(r-2*Mm)**3/(om*(n+1)*(n*r+3*Mm)),
 tr=I*(r-2*Mm)*(12*Mm**3-26*Mm**2*r+12*Mm*r**2-8*r**3+3*Mm*om**2*r**4+2*om**2*r**5)/(3*om*r**2*(3*Mm+2*r)**2),
 dtr=I*(r-2*Mm)**3*(9*Mm+2*r)/(3*om*r*(3*Mm+2*r)**2),
 tth=2*I*(r-2*Mm)*(6*Mm**2-Mm*r+6*r**2)/(om*r**2*(3*Mm+2*r)**2))
def S(Gd):
    return (W['rr']*Gd['rr']+W['rth']*Gd['rth']+W['tth']*Gd['tth']+W['dtth']*sp.diff(Gd['tth'],r)
            +W['tr']*Gd['tr']+W['dtr']*sp.diff(Gd['tr'],r)+W['ddtr']*sp.diff(Gd['tr'],r,2))
# variants: lower indices; mixed (raise first index with g0^aa)
gtt=-1/f; grr=f
Glow=G
Gmix={'tr':gtt*G['tr'],'rr':grr*G['rr'],'tth':gtt*G['tth'],'rth':grr*G['rth']}
Gmix2={'tr':grr*G['tr'],'rr':grr*G['rr'],'tth':G['tth']/r**2,'rth':G['rth']/r**2}
for name,Gd in [('lower',Glow),('mixed_a',Gmix),('mixed_b',Gmix2)]:
    Sx=S(Gd)
    vals=[]
    for rv in [2.3,3.1,4.7,6.2,9.0]:
        L=complex(sp.N(LHS.subs(r,rv),15)); s=complex(sp.N(Sx.subs(r,rv),15)); vals.append(s/L)
    print(name,['%.6f%+.6fi'%(v.real,v.imag) for v in vals])
print('TF (should be 0 with H0=H2):',complex(sp.N(TF.subs(r,3.1))))
