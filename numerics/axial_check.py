# Axial overlap in the same framework as the polar one (Sec. VII D, App. E5). Prints -24.745-12.627i in solver units (= 32 c-_02).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, sys
import cf_gen as cg
src=open(os.path.join(HERE,'..','solvers','cf_gen.py')).read()
# patch: return extra pieces for axial check
src=src.replace("    return w0, +eth*np.trapezoid(integ,ss)/(2*w0*Nplus)",
"""    msk=np.abs(Hm)>1e-4*np.max(np.abs(Hm)); Hm2=Hm**2; Hm2[~msk]=0; Nm=eth*np.trapezoid(Hm2,ss)
    Mn=0.5; Cd=96*np.pi*(Mn*rs-Q2)*(rs-rpn)*(rs-rmn)/rs**8; CTg=24/(16*np.pi)*Cd
    lT2=2; ff=f(rs); fp=((rs-rpn)+(rs-rmn))/rs**2-2*(rs-rpn)*(rs-rmn)/rs**3
    Vt=ff*(lT2*(lT2+1)/rs**2+fp/rs)
    diag=-2/h**2-eth**2*(Vt-w0**2); ab=np.zeros((3,Ng),complex); ab[0,1:]=off; ab[1,:]=diag; ab[2,:-1]=off; b=eth**2*(CTg*Hm)
    ab[1,0]=1;ab[0,1]=0;b[0]=0; ab[1,-1]=1;ab[2,-2]=0;b[-1]=0
    th=solve_banded((1,1),ab,b); I2=Hm*Cd*th; I2[~msk]=0
    return w0, +eth*np.trapezoid(integ,ss)/(2*w0*Nplus), eth*np.trapezoid(I2,ss)/(2*w0*Nm)""")
ns={}; exec(compile(src,'cfx','exec'),ns)
r=ns['run']('1','0',0.37367169-0.08896231j,theta=0.5,S=60,Ng=30001,Wmode='analytic',lT=3)
print("w0 code",r[0]," C3",r[1]," axial",r[2])
