"""Reproduce the three manuscript plates; no measured data are used."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from matplotlib.ticker import FormatStrFormatter
P=Path(__file__).resolve().parent; F=P.parent/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Liberation Sans','mathtext.fontset':'stix','font.size':8.3,
'axes.linewidth':.72,'axes.edgecolor':'#333942','axes.labelcolor':'#18232b','text.color':'#18232b',
'xtick.color':'#27343b','ytick.color':'#27343b','pdf.fonttype':42,'svg.fonttype':'none',
'legend.fontsize':7.7,'legend.frameon':False})
# Reference 14a scientific category colors, made slightly darker for 145 mm ink.
blue='#1269AE'; clay='#D65914'; gray='#4A5263'; teal='#008E89'; purple='#8146A2'; green='#27884D'; ink='#252C3A'
blue_light='#DCEBF8'; orange_light='#FCE9D9'; teal_light='#D9F0EC'; purple_light='#EFE3F5'
mm=1/25.4
def plate(height=58):
    fig,axs=plt.subplots(1,2,figsize=(145*mm,height*mm))
    fig.subplots_adjust(left=.107,right=.982,bottom=.17,top=.87,wspace=.37)
    for ax in axs:
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(direction='out',length=2.7,width=.65,pad=2.6)
        ax.spines[['left','bottom']].set_color('#525963')
    return fig,axs
def title(ax,letter,phrase):
    ax.text(-.16,1.15,letter,transform=ax.transAxes,fontsize=9.3,fontweight='bold',va='top')
    ax.text(-.02,1.147,phrase,transform=ax.transAxes,fontsize=8.55,fontweight='semibold',va='top')
def save(fig,name):
    fig.savefig(F/(name+'.pdf'),facecolor='white')
    fig.savefig(F/(name+'.svg'),facecolor='white')
    fig.savefig(F/(name+'.png'),dpi=240,facecolor='white')
    plt.close(fig)
def write(name,names,rows):
    with (P/name).open('w',newline='') as f: w=csv.writer(f);w.writerow(names);w.writerows(rows)

# Figure 1 — detector response and shifted missing intervals.
fig,(ax,bx)=plate(66)
fig.subplots_adjust(bottom=.24)
title(ax,'a','Sensitivity at large frequency')
title(bx,'b','Three disjoint omitted bands')
xi=np.linspace(-28,28,561);gamma=.65;rho=.58
notch=gamma*(1-np.exp(-(np.maximum(abs(xi)-3,0))**2/4))
fade=np.exp(-xi**2/24); hard=(abs(xi)<=6).astype(float)
ax.axvspan(-7,7,color='#F0F2F6',zorder=-3)
ax.plot(xi,notch,c=blue,lw=1.68,label='Positive limit')
ax.plot(xi,fade,c=teal,lw=1.34,ls=(0,(4,2)),label='Fading response')
ax.step(xi,hard,c=clay,lw=1.25,ls=(0,(2,1.8)),where='mid',label='Finite window')
for j,xp in enumerate([12,18,24]):
    k=np.argmin(abs(xi-xp))
    ax.plot(xi[k],notch[k],marker='o',color=blue,ms=2.9,markeredgecolor='white',markeredgewidth=.35)
ax.plot([-28,-7],[rho,rho],c=blue,ls=(0,(1,3)),lw=.62)
ax.plot([7,28],[rho,rho],c=blue,ls=(0,(1,3)),lw=.62)
ax.set(xlim=(-28,28),ylim=(-.04,1.08),xlabel=r'Frequency $\xi$',ylabel=r'Sensitivity $g(\xi)$',
       xticks=[-24,-12,0,12,24],yticks=[0,.5,1]);ax.yaxis.set_major_formatter(FormatStrFormatter('%g'))
fig.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.505,.02),ncol=3,fontsize=7.2,handlelength=1.8,borderpad=.15,columnspacing=1.65)
ax.text(16,.45,r'$g_\infty=0.65$',c=blue,fontsize=7.5)
L=.75; nn=np.linspace(-27,27,541); spec=np.sinc(L*nn/(2*np.pi))**2
for k,(om,col,pale) in enumerate(zip([-18,0,18],[teal,blue,purple],[teal_light,blue_light,purple_light]),1):
    bx.axvspan(om-7,om+7,color=pale,zorder=-2)
    bx.hlines(1.20,om-7,om+7,color=col,lw=1.6,clip_on=False)
    bx.text(om,1.15,fr'$W_{k}$',ha='center',va='top',fontsize=7.55,color=col)
bx.plot(nn,spec,c=ink,lw=1.25)
bx.set(xlim=(-27,27),ylim=(0,1.25),xlabel=r'Unshifted frequency $\xi$',
       ylabel=r'Relative spectral energy',xticks=[-24,-12,0,12,24],yticks=[0,.5,1])
bx.yaxis.set_major_formatter(FormatStrFormatter('%g'))
write('Detector-Sensitivity-Illustration.csv',['xi','positive_limit_with_notch','fading','finite_window'],zip(xi,notch,fade,hard))
write('Omitted-Band-Illustration.csv',['unshifted_xi','relative_energy','omitted_window_index'],((x,y,next((k for k,c in enumerate([-18,0,18],1) if abs(x-c)<=7),0)) for x,y in zip(nn,spec)))
save(fig,'Detector-Sensitivity')

# Figure 2 — analytical first-order constants (neither panel is fitted).
fig,(ax,bx)=plate(67)
fig.subplots_adjust(bottom=.25,wspace=.32)
title(ax,'a','Scalar compression')
title(bx,'b','Detector sensitivity')
aa=np.linspace(.05,.9,171)
probes=np.array([.1,.3,.5,.7,.9])
ax.plot(aa,np.sqrt(2/(1-aa)),color=clay,lw=1.65,label='Total energy')
ax.plot(aa,np.repeat(np.sqrt(2),aa.size),color=teal,lw=1.26,ls=(0,(4,2)),label='Filtered energy')
ax.plot(aa,np.ones_like(aa),color=blue,lw=1.28,ls=(0,(4,1.5,1,1.5)),label='Full trace')
for values,co,mk in [(np.sqrt(2/(1-probes)),clay,'o'),(np.full(probes.size,np.sqrt(2)),teal,'s'),(np.ones_like(probes),blue,'^')]:
    ax.plot(probes,values,ls='none',marker=mk,ms=3.1,mfc=co,mec='white',mew=.38,zorder=4)
gg=np.linspace(.05,1,191)
pg=np.array([.2,.4,.6,.8,1])
bx.plot(gg,gg**-.5,color=purple,lw=1.70,label='Positive sensitivity')
bx.plot(pg,pg**-.5,ls='none',marker='D',ms=3.15,mfc=purple,mec='white',mew=.38,zorder=4)
for q in (ax,bx):
    q.axhline(1,color='#C1C6D0',lw=.6,ls=(0,(2,3)),zorder=-1)
    q.set(ylim=(.73,4.78),yticks=[1,2,3,4])
ax.set(xlim=(.05,.938),xlabel=r'Density bound $a$',ylabel=r'Limit of $R/\sqrt{L\eta}$',xticks=[.1,.3,.5,.7,.9])
bx.set(xlim=(.045,1.05),xlabel=r'Limiting sensitivity $g_\infty>0$',ylabel=r'Limit of $R_g/\sqrt{L\eta}$',xticks=[.2,.4,.6,.8,1])
fig.legend(handles=[Line2D([],[],c=clay,marker='o',ms=3,lw=1.35,label='Total energy'),
                    Line2D([],[],c=teal,marker='s',ms=3,lw=1.22,ls=(0,(4,2)),label='Filtered energy'),
                    Line2D([],[],c=blue,marker='^',ms=3,lw=1.22,ls='-.',label='Full trace'),
                    Line2D([],[],c=purple,marker='D',ms=3,lw=1.35,label='Positive sensitivity')],
           loc='lower center',bbox_to_anchor=(.525,.026),ncol=4,fontsize=6.7,handlelength=1.35,columnspacing=1.37)
bx.text(.56,2.21,r'$g_\infty^{-1/2}$',color=purple,fontsize=9,ha='left')
write('Compression-Constants.csv',['a','full_trace','filtered_energy','total_energy'],((a,1,np.sqrt(2),np.sqrt(2/(1-a))) for a in aa))
write('Sensitivity-Constants.csv',['limiting_sensitivity','normalized_limit'],zip(gg,gg**-.5))
save(fig,'Sharp-Constants')

# Figure 3 — direct evaluation of analytic transforms, not measured samples.
def expint(x,lo,hi):
    d=hi-lo;return d*np.exp(1j*x*(lo+hi)/2)*np.sinc(x*d/(2*np.pi))
def curve(n,x):
    h=.75/n;w=2*np.pi/h;t=h**.5/4; b=.125
    g=np.zeros_like(x,dtype=complex)
    for j in range(n):
        lo=b+j*h;hi=lo+h
        def e(upper):return (np.exp(-1j*w*lo)*expint(x+w,lo,upper)-np.exp(1j*w*lo)*expint(x-w,lo,upper))/(2j)
        g+=t*e(hi)
        if lo<.25:g+=t*e(min(hi,.25))
    return np.abs(2*np.real(np.conj(expint(x,0,1)+expint(x,0,.25))*g))
fig,(ax,bx)=plate(68)
fig.subplots_adjust(bottom=.312)
title(ax,'a','Spectral cancellation at DC')
title(bx,'b','Peak by cell count')
xx=np.arange(145)*.25; curves=[]
for m,co,ls,mk in [(6,teal,'-','o'),(24,blue,'--','s'),(96,purple,'-.','^'),(384,clay,':','D')]:
    yy=curve(m,xx);yy[0]=0;curves.append(yy)
    ax.plot(xx,yy,c=co,ls=ls,lw=1.29,marker=mk,markersize=2.8,markeredgecolor='white',markeredgewidth=.32,markevery=(17,29),label=fr'$M={m}$')
ax.set_yscale('symlog',linthresh=1.e-6,linscale=.65)
ax.set(xlim=(0,36),ylim=(0,.012),xlabel=r'Frequency $|\xi|$',ylabel='Midpoint error',
       xticks=[0,12,24,36],yticks=[0,1e-5,1e-4,1e-3]);ax.set_yticklabels(['0',r'$10^{-5}$',r'$10^{-4}$',r'$10^{-3}$'])
ax.legend(loc='upper center',bbox_to_anchor=(.48,-.25),ncol=2,fontsize=7.0,labelspacing=.25,columnspacing=1.0,handlelength=1.6,borderpad=.12)
data=np.genfromtxt(P/'Resolution-Table.csv',delimiter=',',names=True); m=data['cells']
bx.loglog(m,data['global_bound'],c='#626578',ls='--',lw=1.20,label='Proved full-family bound')
z=m%6==0
bx.loglog(m[z],data['step_max'][z],c=teal,ls='none',marker='o',ms=4.3,mec='white',mew=.45,label='Sampled peak; zero at DC')
bx.loglog(m[~z],data['step_max'][~z],c=purple,ls='none',marker='D',ms=4.2,mec='white',mew=.45,label='Sampled peak at DC')
bx.set(xlim=(4.8,640),ylim=(1e-6,.8),xlabel=r'Number of cells $M$',ylabel='Midpoint error',
       xticks=[6,24,96,384]);bx.xaxis.set_major_formatter(FormatStrFormatter('%g'));bx.tick_params(axis='both',which='minor',length=1.6,width=.48)
bx.legend(loc='upper center',bbox_to_anchor=(.53,-.25),fontsize=6.75,borderpad=.12,labelspacing=.23,handlelength=1.65)
write('Sampled-Midpoint-Curves.csv',['xi','M6','M24','M96','M384'],zip(xx,*curves))
save(fig,'Resolution-Check')
