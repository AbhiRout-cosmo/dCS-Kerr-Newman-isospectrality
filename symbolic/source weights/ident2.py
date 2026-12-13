# 30-digit numeric diagnostics of the trace-free projection, L = 6..132 and non-integer L (needs GY.pkl).
import sympy as sp, pickle, numpy as np
t,r,th,ph=sp.symbols('t r theta phi'); M,w,L=sp.symbols('M omega L'); y,yp=sp.symbols('y yp')
G=pickle.load(open('GY.pkl','rb'))
c=sp.symbols('c0:8')
fun={'H0':sp.Lambda(r,sp.sin(c[1]*r)/r+c[2]+c[6]*(1+c[0]*r)/(r**2+3)),'H2':sp.Lambda(r,sp.sin(c[1]*r)/r+c[2]),
     'H1':sp.Lambda(r,sp.exp(-c[3]*r)*r),'K':sp.Lambda(r,sp.cos(c[4]*r)/(r+c[5]))}
def sub(e):
    for n_,Lm in fun.items(): e=e.replace(sp.Function(n_),Lm)
    return e.doit()
th1=sp.Rational(7,10)
def comp(e,yv,ypv): return sub(e.subs(th,th1).subs({y:yv,yp:ypv}).subs(t,0))
A={}
for k,nm in [((0,1),'tr'),((1,1),'rr'),((0,2),'tth'),((1,2),'rth')]:
    A[nm+'_y']=comp(G[k],1,0); A[nm+'_yp']=comp(G[k],0,1)
TFe=G[(2,2)]-G[(3,3)]/sp.sin(th)**2
A['TF_y']=comp(TFe,1,0); A['TF_yp']=comp(TFe,0,1)
n=(L-2)/2; f=1-2*M/r; I=sp.I
H2f=fun['H2'](r); Kf=fun['K'](r)
psi=r/(n+1)*(Kf+(r-2*M)/(n*r+3*M)*(H2f-r*sp.diff(Kf,r)))
VZ=f*(2*n**2*(n+1)*r**3+6*n**2*M*r**2+18*n*M**2*r+18*M**3)/(r**3*(n*r+3*M)**2)
LHS=f*sp.diff(f*sp.diff(psi,r),r)+(w**2-VZ)*psi
W=dict(rr=(r-2*M)**2/(n*r+3*M), TF=(r-2*M)/r**2, rth=2*(r-2*M)**2/(r*(n*r+3*M)),
 dtth=-2*I*(r-2*M)**2/(w*r*(n*r+3*M)), ddtr=I*(r-2*M)**3/(w*(n+1)*(n*r+3*M)),
 tr=I*(r-2*M)*(12*M**3+2*M**2*n*r-30*M**2*r+2*M*n**2*r**2-4*M*n*r**2+3*M*w**2*r**4+12*M*r**2-2*n**2*r**3+n*w**2*r**5)/(w*r**2*(n+1)*(n*r+3*M)**2),
 dtr=-I*(r-2*M)**2*(18*M**2+5*M*n*r-15*M*r+n**2*r**2-3*n*r**2)/(w*r*(n+1)*(n*r+3*M)**2),
 tth=2*I*(r-2*M)*(6*M**2+M*n*r-3*M*r+n**2*r**2+n*r**2)/(w*r**2*(n*r+3*M)**2))
tr,rr,tth,rth=A['tr_y'],A['rr_y'],A['tth_yp'],A['rth_yp']
S=(W['rr']*rr+W['rth']*rth+W['tth']*tth+W['dtth']*sp.diff(tth,r)+W['tr']*tr+W['dtr']*sp.diff(tr,r)+W['ddtr']*sp.diff(tr,r,2))
syms=(r,L,M,w)+c
f_L=sp.lambdify(syms,LHS,'mpmath'); f_S=sp.lambdify(syms,S,'mpmath')
f_chk={k:sp.lambdify(syms,A[k],'mpmath') for k in ['tr_yp','rr_yp','tth_y','rth_y','TF_y','TF_yp']}
pickle.dump(dict(LHS=LHS,S=S,A=A,W=W),open('ident.pkl','wb'))
import mpmath as mp; mp.mp.dps=30

rng=np.random.default_rng(3)
for c6 in [0, mp.mpf('0.8')]:
  print('--- c6 =',c6)
  cv=[mp.mpf(x) for x in rng.uniform(0.3,1.3,8)]; cv[6]=mp.mpf(c6)
  for Lv in [6,12,20,30,42,90,132, mp.mpf('7.37')]:
    out=[]
    for rv in [mp.mpf('2.7'),mp.mpf('5.3'),mp.mpf('11.1')]:
      args=(rv,Lv,mp.mpf(1),mp.mpc('0.37','-0.09'))+tuple(cv)
      Lh=f_L(*args); Sv=f_S(*args); res=Lh-Sv
      if c6==0:
        out.append(mp.nstr(abs(res)/abs(Lh),3)+' |scal yp| '+mp.nstr(max(abs(f_chk[k](*args)) for k in ['tr_yp','rr_yp','tth_y','rth_y']),3)+' TF '+mp.nstr(abs(f_chk['TF_y'](*args))+abs(f_chk['TF_yp'](*args)),3))
      else:
        wtf=(rv-2)/rv**2; Ty=f_chk['TF_y'](*args); Typ=f_chk['TF_yp'](*args)
        out.append('res/(wTF*TFyp)='+mp.nstr(res/(wtf*Typ),8)+' TFy/TFyp='+mp.nstr(Ty/Typ,8))
    print(Lv,out,flush=True)
