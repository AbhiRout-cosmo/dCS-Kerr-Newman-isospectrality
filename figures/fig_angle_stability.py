# Fig. 6 (App. F3): scaling-angle stability of the complex-scaling cores.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import json, numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':0.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False})
F=[d for d in json.load(open(os.path.join(DATA,'validation','theta_scan_fixed.json'))) if d['th']>=0.35]; O=json.load(open(os.path.join(DATA,'validation','theta_scan_old.json')))
LV={'C3':-0.8295144780-0.4339408807j,'C1':0.4761590494+0.1949203115j,'tot':-0.1045200161-0.0585568890j}
col={'C3':'#0072B2','C1':'#D55E00','tot':'#009E73'}; mk={'C3':'o','C1':'s','tot':'^'}
lab={'C3':r'$\mathcal{C}_3$','C1':r'$\mathcal{C}_1$','tot':r'$\delta\omega^{+}$'}
fig,ax=plt.subplots(1,2,figsize=(7.0,2.9))
for p,part in enumerate([np.real,np.imag]):
    a=ax[p]
    for k in ['C3','C1','tot']:
        tf=[d['th'] for d in F]; vf=[part(complex(*d[k])) for d in F]
        to=[d['th'] for d in O]; vo=[part(complex(*d[k])) for d in O]
        a.plot(to,vo,mk[k],color='#999',mfc='white',ms=4.5,mew=0.9,ls=':',lw=0.7)
        a.plot(tf,vf,mk[k]+'-',color=col[k],ms=4.5,lw=1.1,label=lab[k])
        a.axhline(part(LV[k]),color=col[k],ls='--',lw=0.8)
    a.set_xlabel(r'scaling angle $\theta$'); a.set_ylabel(['Re','Im'][p]); a.grid(alpha=0.25,lw=0.5)
ax[0].plot([],[],'o',color='#999',mfc='white',ls=':',label='pre-correction'); ax[0].legend(fontsize=8,loc='center right',bbox_to_anchor=(0.99,0.30),ncol=2)
fig.tight_layout(pad=0.4); fig.savefig('fig_angle_stability.pdf',bbox_inches='tight'); fig.savefig('fig_angle_stability.png',dpi=170,bbox_inches='tight')
