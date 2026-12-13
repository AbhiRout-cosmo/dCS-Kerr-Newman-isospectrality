# Fig. 3: (a) spin scaling of the polar mixing vs axial shift, (b) backbone charge ratio with 1 + c2 q^2 fit.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import csv, numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
mpl.rcParams.update({'font.size':9.5,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'figure.dpi':150})
W={'b':'#0072B2','o':'#D55E00','g':'#009E73'}
fig,(a,b)=plt.subplots(2,1,figsize=(3.4,4.3))
# (a) spin scaling, normalised to the axial shift (contravariant partition): |dw+_mix/dw-| = 0.68 chi^2
chi=np.linspace(0,0.6,200); R=0.68
a.plot(chi,np.ones_like(chi),'-',color=W['o'],lw=1.5,label=r'axial $|\delta\omega^{-}|\propto\zeta$')
a.plot(chi,R*chi**2,'--',color=W['b'],lw=1.6,label=r'polar mixing $|\delta\omega^{+}_{\rm mix}|\propto\chi^{2}\zeta$')
a.set_xlabel(r'$\chi=a/M$'); a.set_ylabel(r'$|\delta\omega|\,/\,|\delta\omega^{-}|$')
a.set_xlim(0,0.6); a.set_ylim(0,1.25); a.legend(fontsize=7.5,loc='center left',bbox_to_anchor=(0.0,0.62)); a.grid(alpha=0.25,lw=0.5)
a.text(0.02,0.92,'(a)',transform=a.transAxes,fontweight='bold')
# (b) charge enhancement (backbone)
d=[r for r in csv.reader(open(os.path.join(DATA,'charge','charge_sweep_q.csv')))][1:]
q=np.array([float(r[3]) for r in d]); dw=np.array([float(r[10])+1j*float(r[11]) for r in d]); Rm=np.abs(dw)/abs(dw[0])
m=(q>0)&(q<0.21); x=q[m]**2; c2=np.linalg.lstsq(np.vstack([x,x**2]).T,Rm[m]-1,rcond=None)[0][0]
qq=np.linspace(0,0.6,400)
b.axvspan(0,0.2,color=W['g'],alpha=0.07); b.text(0.1,1.17,'weak-charge',fontsize=7.5,color=W['g'],ha='center')
b.plot(qq,PchipInterpolator(q,Rm)(qq),'-',color=W['b'],lw=1.3,label='computed (backbone)')
b.plot(q,Rm,'o',color=W['b'],ms=4.2,mfc='white',mew=1.2,zorder=5)
b.plot(qq,1+c2*qq**2,':',color=W['o'],lw=1.5,label=r'$1+c_{2,\rm mag}^{\rm bb}q^{2}$, $c_{2,\rm mag}^{\rm bb}\simeq%.2f$'%c2)
b.set_xlabel(r'$q=Q/M$'); b.set_ylabel(r'$|\delta\omega^{+}(q)|/|\delta\omega^{+}(0)|$')
b.set_xlim(0,0.6); b.set_ylim(0.98,1.75); b.legend(fontsize=7.5,loc='upper left',bbox_to_anchor=(0.0,0.9)); b.grid(alpha=0.25,lw=0.5)
b.text(0.02,0.92,'(b)',transform=b.transAxes,fontweight='bold')
fig.tight_layout(pad=0.4,h_pad=0.8)
fig.savefig('fig34_scaling.pdf',bbox_inches='tight'); fig.savefig('fig34_scaling.png',dpi=200,bbox_inches='tight')
print('c2mag=%.4f  R(0.6)=%.4f'%(c2,Rm[-1]))
