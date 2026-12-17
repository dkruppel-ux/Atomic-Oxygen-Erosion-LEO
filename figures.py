"""Generate the paper figures and auxiliary sensitivity tables."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from erosion import HEIGHTS, OUT, SOLAR, depth, fluence, save

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':'#263649','axes.axisbelow':True})
blue, teal, red = '#224978','#00847c','#b54424'
h = np.array(list(HEIGHTS))
f = np.loadtxt(OUT/'resolution.csv',delimiter=',',skiprows=1)[:,2].reshape(5,3)
k = depth(f,'Kapton H',5)


def plot(ylabel, xlabel='Altitude (km)'):
    fig,ax = plt.subplots(figsize=(7,3.55),layout='constrained')
    ax.grid(axis='y',color='#d9dfe4')
    ax.set(xlabel=xlabel,ylabel=ylabel)
    if xlabel=='Altitude (km)':
        ax.set_xticks(h)
    return ax


def finish(name, columns=3):
    plt.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=columns,frameon=False)
    plt.savefig(OUT/(name+'.png'),dpi=220)
    plt.close()


a=plot('Annual fluence (atoms/cm²)')
for j,c in enumerate([blue,teal,red]):
    a.semilogy(h,f[:,j],marker='o',label=f'{SOLAR[j]} sfu',color=c)
finish('fluence')

a=plot('Equivalent recession (µm)','Duration (years)')
for y,c,label in [(k[2,1],blue,'Kapton H, 500 km'),(k[3,1],teal,'Kapton H, 600 km'),
                  (k[1,1]/15,red,'FEP, 400 km')]:
    a.plot([0,10],[0,2*y],color=c,label=label,lw=2)
a.axhline(50,color='0.3',ls='--')
a.set(xticks=range(11),xlim=(0,10),ylim=(0,160))
finish('duration')

a=plot('Five-year recession (µm)','F10.7 (sfu)')
rows=[]
for i,c in zip([2,3,4],[blue,teal,red]):
    x=np.arange(70,211,10)
    y=[depth(fluence(int(h[i]),int(s)),'Kapton H',5) for s in x]
    rows.extend(zip([h[i]]*len(x),x,y))
    a.plot(x,y,'.-',color=c,label=f'{h[i]} km')
    a.plot(x[[0,-1]],[y[0],y[-1]],ls=':',color=c)
    a.scatter([140],[np.mean([y[0],y[-1]])],color=c,marker='D')
a.set_xticks(x[::2].tolist()+[140])
finish('solar')
save('sweep','km sfu five_year_K_um',rows)

a=plot('Excess over constant forcing (%)')
bars=a.bar(h,100*(k[:,[0,2]].mean(axis=1)/k[:,1]-1),width=56,color=blue)
a.bar_label(bars,fmt='%.1f%%',padding=3)
a.set_ylim(0,150)
plt.savefig(OUT/'excess.png',dpi=220)
plt.close()

a=plot('Five-year FEP recession (µm)','Erosion yield (10⁻²⁵ cm³/atom)')
e=np.array([1.69,2,2.37])
rows=[]
for j,c in enumerate([blue,teal,red]):
    y=f[1,j]*5*e*1e-21
    a.plot(e,y,'o-',label=f'{SOLAR[j]} sfu',color=c)
    rows.extend(zip([SOLAR[j]]*3,e,y))
a.set_xticks(e)
a.axhline(50,color='0.3',ls='--')
finish('yield')
save('fep','sfu yield_1e-25 five_year_FEP_400km_um',rows)

a=plot('Five-year recession (µm)')
for factor,label,c,dx in [(1,'Kapton H',blue,-22),(2.99/3,'PEEK',teal,0),(1/15,'FEP',red,22)]:
    a.bar(h+dx,k[:,1]*factor,width=20,label=label,color=c)
a.set_yscale('log')
a.set_ylim(.1,5000)
a.axhline(50,color='0.3',ls='--')
finish('materials')

a=plot('Three-year recession (µm)','Fraction at 210 sfu (%)')
x=np.linspace(0,100,101)
y=.6*(k[2,0]+(k[2,2]-k[2,0])*x/100)
a.plot(x,y,color=blue,label='70 / 210 sfu mixture',lw=2)
a.axhline(50,color='0.3',ls='--',label='50 µm allowance')
a.scatter([50],[.6*k[2,1]],s=55,marker='D',color=red,label='Constant 140 sfu')
a.scatter([50],[y[50]],s=55,color=blue)
a.set(xlim=(0,100),ylim=(0,140))
finish('fraction')

a=plot('Recession relative to 50 µm','Mission duration (years)')
grid=k[:,1,None]*np.array([1,3,5,10])/250
a.clear()
from matplotlib.colors import TwoSlopeNorm
a.imshow(np.log10(grid),cmap='RdBu_r',norm=TwoSlopeNorm(0,-2,2),aspect='auto')
a.set(xticks=range(4),xticklabels=[1,3,5,10],yticks=range(5),yticklabels=h,
      ylabel='Altitude (km)',xlabel='Mission duration (years)')
for (i,j),v in np.ndenumerate(grid):
    a.text(j,i,f'{v:.2f} ×',ha='center',va='center',color='white' if abs(np.log10(v))>1.12 else '#102033')
plt.savefig(OUT/'grid.png',dpi=220)
plt.close()
