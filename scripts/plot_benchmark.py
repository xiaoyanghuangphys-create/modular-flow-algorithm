"""Publication figures from resolved measurements. Run fit_scaling.py first."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from fit_scaling import DATA, FIXED, ROOT, observations, scaled

OUT = ROOT / "figures/newsom_levin"
COLORS = ["#163962", "#2477a7", "#159286", "#82a632", "#c17917", "#b9433b", "#702c7a"]
GEOM = ["scaled", "fixed_1_1", "fixed_4_4", "fixed_8_8", "fixed_2_5"]
LABELS = [r"$a=c=\ell$", "$a=c=1$", "$a=c=4$", "$a=c=8$", "$a=2, c=5$"]
REGIMES = [(0.01, r"Finite Markov length  ·  $r=0.01$"),
           (0, r"Algebraic CMI  ·  $r=0$")]


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ["png","pdf"]:
        fig.savefig(OUT / (name+"."+ext), dpi=180, bbox_inches="tight", pad_inches=.10)
    plt.close(fig)


def axes(nrows, ncols, size):
    fig, axs = plt.subplots(nrows, ncols, figsize=size, constrained_layout=True, squeeze=False)
    for ax in axs.flat:
        ax.grid(True, which="major", lw=0.45, color="#c9d1d8")
        ax.set_axisbelow(True)
        ax.spines[["right","top"]].set_visible(False)
    return fig, axs


def line(ax, frame, x, y, color, **kwargs):
    group = frame.sort_values(x)
    ax.plot(group[x], group[y], color=color, **kwargs)


def cmi_fig(cmi):
    fig, axs = axes(2, 3, (10.2, 5.6))
    for col, (u, grp) in enumerate(scaled(cmi).groupby("u")):
        for j, (r, series) in enumerate(grp.groupby("r")):
            for row in [0,1]:
                ax = axs[row,col]
                line(ax,series,"ell","eta",COLORS[j], marker=".", ms=3, label=f"{r:g}")
                ax.set(yscale="log",xlabel=r"Buffer width $\ell$",ylim=(1.e-17, .05))
                if row == 1:
                    ax.set_xscale("log")
                if col == 0:
                    ax.set_ylabel(r"Conditional mutual information $\eta$")
        axs[0,col].set_title(f"$u={u:g}$")
    axs[1,2].legend(title="Initial filling $r$", ncols=2, fontsize=7, loc="lower left")
    save(fig,"fig1_cmi")


def time_fig(flow):
    fig, axs = axes(1, 2, (9.4, 4.0))
    for ax, (r,title) in zip(axs[0],REGIMES):
        for j, ell in enumerate([2,4,8,16,32,64,128]):
            g=flow.query('r==@r and ell==@ell and t<=10')
            if g.empty:
                continue
            line(ax,g,"t","error",COLORS[j],marker=".",ms=2.6,label=str(ell))
            short=g[g.t<=1].sort_values("t")
            ax.plot(short.t,short.slope*short.t,ls="--",lw=1,color=COLORS[j])
        ax.set(xscale="log",yscale="log",xlabel="Modular time $t$",title=title)
        ax.set_ylabel(r"State-weighted error $E$")
    handles,labels=axs[0,1].get_legend_handles_labels()
    axs[0,1].legend(handles+[Line2D([],[],ls="--",color="0.35")], labels+["Wick slope × $t$"],
                    loc="lower right",ncols=2,title=r"Buffer width $\ell$",fontsize=8)
    save(fig,"fig2_time")


def spatial_fig(flow):
    fig, axs = axes(3, 2, (8.7,8.3))
    for j,(r,title) in enumerate(REGIMES):
        for row in [0,1]:
            ax=axs[row,j]
            for k,t in enumerate(FIXED):
                g=flow[(flow.r==r)&(flow.t==t)]
                line(ax,g,"ell","error",COLORS[k],marker=".",ms=3,label=f"{t:g}")
            ax.set(yscale="log",xlabel=r"Buffer width $\ell$",ylabel=r"Patching error $E$")
            if row==1:
                ax.set_xscale("log")
        axs[0,j].set_title(title)
        ax=axs[2,j]
        for k,ell in enumerate([2,8,32]):
            g=flow[(flow.r==r)&(flow.ell==ell)&(flow.t>=1)]
            line(ax,g,"t","error",COLORS[k*2],label=str(ell))
        ax.set(xlabel="Modular time $t$",ylabel=r"Patching error $E$",ylim=(0,2.02))
    axs[0,1].legend(title="Modular time $t$",loc="upper right",fontsize=8,ncols=2)
    axs[2,1].legend(title=r"Buffer width $\ell$",loc="lower right",fontsize=8,ncols=3)
    save(fig,"fig2b_width_and_late_time")


def ratios_fig(flow):
    fig, axs = axes(3, 2, (9.1,8.4))
    for j,(r,title) in enumerate(REGIMES):
        data=flow[flow.r==r]
        for k,t in enumerate(FIXED):
            g=data[data.t==t]
            line(axs[0,j],g,"ell","error_over_root_eta",COLORS[k],marker=".",ms=3,label=f"{t:g}")
            line(axs[2,j],g[g.bound<2],"ell","error_over_bound",COLORS[k],marker=".",ms=3)
        short=data[data.t==.2]
        line(axs[0,j],short,"ell","slope_over_root_eta","0.25",ls="--",label="Wick slope")
        for metric,co,ls,label in [("error",COLORS[0],"-","Measured $E$"),
                                   ("bound",COLORS[5],"--","Theorem bound"),
                                   ("candidate",COLORS[2],":",r"$\kappa\sqrt{\eta}$")]:
            line(axs[1,j],short,"ell",metric,co,ls=ls,label=label)
        for i,ylabel in enumerate([r"Ratio to $\sqrt{\eta}$",r"Error scale at $t=0.2$",
                                    "Ratio to uncapped bound"]):
            axs[i,j].set(xscale="log",yscale="log",xlabel=r"Buffer width $\ell$",ylabel=ylabel)
        axs[0,j].set_title(title)
    axs[0,1].legend(loc="lower center",ncols=3,fontsize=7,bbox_to_anchor=(.5, 1.11),
                    title="Modular time $t$")
    axs[1,1].legend(loc="upper right",fontsize=7)
    save(fig,"fig3_bounds")


def length_fig():
    fits=pd.read_csv(DATA/"fits.csv")
    g=fits[(fits.geometry=="scaled")&(fits.u==1)&(fits.model=="exp_power")&(fits.r>0)].copy()
    g["xi"]=1/g.rate
    fid="2<=q*ell<=14"
    fig, axs=axes(1,2,(9.5,3.9))
    ax, ratio_ax=axs[0]
    rates=g[(g.t==.2)&(g.window==fid)]
    for metric,color,label in [("eta",COLORS[0],r"$\xi_M$"),("error",COLORS[5],r"$\xi_{\rm mod}(0.2)$")]:
        data=rates[rates.metric==metric].sort_values("r")
        ax.plot(data.r,data.xi,"o",mfc="white",color=color,label=label,zorder=4)
    rs=np.geomspace(.00008,.12,80)
    mass=np.arccosh(1-np.log1p(-2*rs))
    ax.plot(rs,.5/mass,ls=":",color=COLORS[0],label="$1/(2q)$")
    ax.plot(rs,1/mass,ls="--",color=COLORS[5],label="$1/q$")
    for k,t in enumerate([.05,.2,1,2]):
        v=g[g.t==t].pivot(index=["r","window"],columns="metric",values="xi").dropna()
        v["ratio"]=v.error/(2*v.eta)
        s=v.ratio.unstack()
        y=s[fid].dropna()
        h,=ratio_ax.plot(y.index,y,marker="o",ms=4,color=COLORS[k+1],label=f"{t:g}")
        ratio_ax.fill_between(s.index,s.min(axis=1),s.max(axis=1),color=h.get_color(),alpha=.08)
    ratio_ax.axhline(1,color="0.25",ls=":",lw=1)
    ax.set(xscale="log",yscale="log",xlabel="Initial filling $r$",ylabel="Decay length (sites)")
    ratio_ax.set(xscale="log",xlabel="Initial filling $r$",ylabel=r"$\xi_{\rm mod}(t)/(2\xi_M)$")
    ax.legend(ncols=2,loc="upper right")
    ratio_ax.legend(title="Modular time $t$",loc="best",ncols=2)
    save(fig,"fig4_lengths")


def endpoint_fig(flow):
    fig, axs=axes(2,2,(8.8,5.9))
    for j,(r,title) in enumerate(REGIMES):
        for k,geom in enumerate(GEOM):
            g=flow[(flow.r==r)&(flow.geometry==geom)&(flow.u==1)&(flow.t==.2)]
            line(axs[0,j],g,"ell","eta",COLORS[k],marker=".",ms=3,label=LABELS[k])
            line(axs[1,j],g,"ell","error_over_root_eta",COLORS[k],marker=".",ms=3)
        for i,yl in enumerate([r"CMI $\eta$",r"$E(0.2)/\sqrt{\eta}$"]):
            axs[i,j].set(xscale="log",yscale="log",xlabel=r"Buffer width $\ell$",ylabel=yl)
        axs[0,j].set_title(title)
    axs[0,1].legend(fontsize=8,loc="lower left",ncols=2)
    save(fig,"figS1_endpoints")


def main():
    plt.rcParams.update({"font.size":9,"axes.titlesize":11,"legend.fontsize":8,"legend.edgecolor":"none",
                         "axes.labelcolor":"#203144","text.color":"#203144","axes.edgecolor":"#697782",
                         "pdf.fonttype":42,"lines.linewidth":1.55})
    cmi, flow=observations()
    primary=flow[(flow.u==1)&(flow.geometry=="scaled")]
    cmi_fig(cmi)
    time_fig(primary)
    spatial_fig(primary)
    ratios_fig(primary)
    length_fig()
    endpoint_fig(flow)


if __name__ == "__main__":
    main()
