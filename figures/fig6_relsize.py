# Fig. 4: fractional size |M dw+_mix|/|M w0(chi)| using the Kerr l=2, m=0 baseline (qnm package).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, json, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
import qnm, warnings; warnings.filterwarnings('ignore')
mpl.rcParams.update({'font.size':11,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False})
A=4*np.pi**3*(-0.10451997-0.05855695j)       # M dw+ = A chi^2 zeta  (zeta = alpha^2/(beta kappa M^4))
AYY=A/(128*np.pi**2)                           # per zeta_YY = 16 pi alpha^2/(beta M^4)
seq=qnm.modes_cache(s=-2,l=2,m=0,n=0)
chi=np.linspace(0,0.6,61); w=np.array([seq(a=max(x,1e-10))[0] for x in chi])
fig,ax=plt.subplots(figsize=(4.1,3.1))
for z,c,ls in [(1.0,'#0072B2','-'),(0.3,'#D55E00','--'),(0.1,'#009E73',':')]:
    ax.plot(chi,100*abs(AYY)*chi**2*z/abs(w),ls,color=c,lw=1.6,label=r'$\zeta_{\rm YY}=%g$'%z)
ax.set_xlabel(r'$\chi=a/M$'); ax.set_ylabel(r'$100\,|M\delta\omega^{+}_{\rm mix}|/|M\omega_{0}(\chi)|$')
ax.set_xlim(0,0.6); ax.set_ylim(0,1.2)
ax.legend(fontsize=9,loc='upper left',title=r'polar $\ell=2,\ m=0,\ Q=0$',title_fontsize=9)
ax.grid(alpha=0.25,lw=0.5); fig.tight_layout(pad=0.5)
fig.savefig('fig6_relsize.pdf',bbox_inches='tight'); fig.savefig('fig6_relsize.png',dpi=200,bbox_inches='tight')
print('A',A,'AYY',AYY,'frac chi=.6 zYY=1: %.4f%%'%(100*abs(AYY)*.36/abs(w[-1])),'Schw denom: %.4f%%'%(100*abs(AYY)*.36/abs(w[0])))
ax_frac=abs(-0.7733-0.3946j)/(16*np.pi)/abs(w[0]); print('axial frac zYY=1: %.3f%%'%(100*ax_frac))
