from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

mpl.rcParams.update({
    "text.usetex": False, "mathtext.fontset": "cm", "font.family": "serif", "font.serif": ["cmr10"],
    "font.size": 11, "axes.labelsize": 13, "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5, "legend.fontsize": 10,
    "axes.linewidth": .65, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.size": 4, "ytick.major.size": 4, "xtick.minor.size": 2,
    "ytick.minor.size": 2, "pdf.fonttype": 42,
    "text.latex.preamble": r"\usepackage{amsmath}",
    "savefig.facecolor": "white",
})
sigma=10
r0=sigma*(sigma+3)/(sigma-1)
rm,rp=40-10*np.sqrt(3),40+10*np.sqrt(3)
r=np.linspace(r0,115,1801)
BH=((sigma-1)*r-sigma*(sigma+3))/(r+sigma)
bH=lambda r,h: ((sigma-1)*r-sigma*(sigma+3))/((r+sigma)*(r+h-1))
fig, ax=plt.subplots(1,2,figsize=(7.3,3.22))
fig.subplots_adjust(left=.098,right=.982,bottom=.17,top=.92,wspace=.30)
blue="#275D85"; orange="#B45D1B"; green="#43734E"; gray="#555555"; red="#A13C32"
for a in ax:
    a.set_xlim(10,115)
    a.set_xlabel(r"$r$")
    a.xaxis.set_major_locator(MultipleLocator(20))
    a.xaxis.set_minor_locator(MultipleLocator(10))
    a.grid(axis="y",color="#dce2e6",lw=.48,alpha=.80)
    a.set_axisbelow(True)
    a.tick_params(top=True,right=True)
    for pos in a.spines:
        a.spines[pos].set_color("#34393c")
# Left: full b_H curves for 3 h values, same sigma
a=ax[0]
a.set_ylabel(r"$b_H$")
a.set_ylim(0,.14)
a.yaxis.set_major_locator(MultipleLocator(.02))
a.yaxis.set_minor_locator(MultipleLocator(.01))
a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
for h,color,ls in [(0.25,blue,(0,(5,2.5))),(1,orange,"-"),(3,green,(0,(1.4,2.0)))]:
    a.plot(r,bH(r,h),label=rf"$h={h:g}$",color=color,ls=ls,lw=1.55,solid_capstyle="round",zorder=3)
a.axhline(.1,color=gray,lw=.95,ls=(0,(6,2.5)),label=r"$b=0.1$",zorder=2)
for rr in (rm,rp):
    a.plot(rr,.1,"o",ms=4.4,mfc="white",mec=orange,mew=1.15,zorder=5)
a.legend(loc="lower right",frameon=False,handlelength=2.45,labelspacing=.36,borderaxespad=.76)
a.text(.035,.95,r"(a)",transform=a.transAxes,ha="left",va="top",fontsize=11)
# Right: effective Lorenz damping path and classical Hopf locus
a=ax[1]
a.set_ylabel(r"$B$")
a.set_ylim(0,12)
a.yaxis.set_major_locator(MultipleLocator(2))
a.yaxis.set_minor_locator(MultipleLocator(1))
a.plot(r,BH,color=blue,lw=1.7,label=r"Classical Hopf locus",zorder=3)
a.plot(r,.1*r,color=red,lw=1.6,label=r"$B=0.1r$",zorder=3)
ri=np.linspace(rm,rp,500)
bi=((sigma-1)*ri-sigma*(sigma+3))/(ri+sigma)
a.fill_between(ri,.1*ri,bi,color="#DDE8EF",alpha=.9,zorder=1)
for rr,txt,offset in [(rm,r"$r_-$",(12,-13)),(rp,r"$r_+$",(9,-17))]:
    a.vlines(rr,0,.1*rr,color="#7D8791",lw=.7,ls=(0,(2.5,3.0)),zorder=2)
    a.plot(rr,.1*rr,"o",ms=4.7,mfc="white",mec="#212121",mew=1.1,zorder=5)
    a.annotate(txt,(rr,.1*rr),xytext=offset,textcoords="offset points",fontsize=11,
               ha="center",va="center",color="#292929")
a.legend(loc="upper left",bbox_to_anchor=(.025,.86),frameon=False,handlelength=2.3,labelspacing=.42,borderaxespad=.2)
a.text(.035,.95,r"(b)",transform=a.transAxes,ha="left",va="top",fontsize=11)
out=Path(__file__).resolve().parent
fig.savefig(out/"hopf_locus.pdf")
