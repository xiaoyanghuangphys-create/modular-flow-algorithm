"""Regenerate resource figures from selected schedules and fixed-buffer estimates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/modular_resources"
OUT = ROOT / "figures/modular_resources"
FILLS = (0.1, 0.01, 0.)
METHODS = ("empirical", "cmi")
COLORS = {"empirical": "#176a84", "cmi": "#bd562a", "global": "#262a32"}
NAMES = {"empirical": "Measured patches", "cmi": "CMI bound", "global": "Global Lim–Kim"}
STYLES = {"empirical": "-", "cmi": "--", "global": "-"}
MARKERS = {"empirical": "o", "cmi": "D", "global": "s"}
VALID = ("win", "loss")
STATUS_MARKERS = {"win": "o", "loss": "o", "infeasible": "x", "unresolved": "$?$", "global": "s"}
STATUS_NAMES = {"win": "Local win", "loss": "Local loss", "infeasible": "Infeasible",
                "unresolved": "Unresolved", "global": "Global fallback"}
FIXED_COLOR = "#687981"
FIXED_STYLES = (":", (0, (4, 2, 1, 2)), (0, (6, 2)), (0, (2, 2)))


def read_tables():
    selected = pd.read_csv(DATA / "selected.csv")
    fixed = pd.read_csv(DATA / "fixed.csv")
    for frame in (selected, fixed):
        unknown = set(frame.status.dropna()) - set(STATUS_MARKERS)
        if unknown:
            raise ValueError(f"Unknown schedule statuses: {unknown}")
        resolved=frame[frame.status.isin(VALID)]
        if (resolved.k < 2).any() or (resolved.spatial >= resolved.eps).any():
            raise ValueError("A plotted local schedule lacks two slabs or residual tolerance")
        logged=resolved[["log10_cost","log10_global"]].to_numpy()
        if not np.isfinite(logged).all():
            raise ValueError("A resolved schedule has a non-finite cost")
        wins=resolved.status=="win"
        if (wins != (resolved.log10_cost < resolved.log10_global)).any():
            raise ValueError("A local outcome disagrees with its matched global baseline")
    return selected, fixed


def primary(frame, time="N"):
    mask = ((frame.eps == .001) & (frame.cutoff == 1) &
            (frame.policy == "residual") & (frame.factor == 1))
    mask &= frame["T"] == (frame.N if time == "N" else 1)
    return frame.loc[mask]


def refined_primary(selected, time="N"):
    """Keep the main abscissas and add first wins on the dense size scans."""
    base = primary(selected, time)
    sizes = np.sort(base.N.unique())
    parts = [base[base.budget == "global"]]
    for method, source in [("cmi","refined_cmi.csv"), ("empirical","refined_measured.csv")]:
        rows = pd.read_csv(DATA/source)
        rows = rows[rows["T"] == (rows.N if time=="N" else 1)].copy()
        rows["budget"] = method
        first = rows[rows.status=="win"].groupby("r").N.transform("min")
        extra = rows[rows.status=="win"].loc[lambda x:x.N==first]
        rows = pd.concat([rows[rows.N.isin(sizes)],extra]).drop_duplicates(["r","N"])
        coarse = base[base.budget==method]
        parts.append(pd.concat([rows,coarse]).drop_duplicates(["r","N"]))
    return pd.concat(parts,ignore_index=True)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        metadata={"CreationDate":None} if ext=="pdf" else None
        fig.savefig(OUT / f"{name}.{ext}", dpi=240, bbox_inches="tight", pad_inches=.12,
                    metadata=metadata)
    plt.close(fig)


def tidy(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#d8dfe2", lw=.65)
    ax.set_axisbelow(True)


def site_axis(ax, sizes):
    # Equal spacing per doubling makes outcomes at small N legible in the strips.
    ticks = [2**i for i in range(0, 20) if sizes[0] <= 2**i <= sizes[-1]]
    stride = max(1, int(np.ceil(len(ticks)/7)))
    ax.set_xscale("log", base=2)
    ax.set_xticks(ticks[::stride], [str(n) for n in ticks[::stride]])
    ax.set_xlim(sizes[0]/1.11, sizes[-1]*1.11)
    ax.xaxis.set_minor_locator(NullLocator())


def panel_title(ax, r):
    label = "Dark mode" if r == 0 else "Initial filling"
    ax.set_title(f"{label}   $r={r:g}$", loc="left", pad=8)


def by_size(group, sizes):
    if group.N.duplicated().any():
        raise ValueError("Expected one selected schedule per system size in this panel")
    return group.set_index("N").reindex(sizes)


def schedule_line(ax, group, sizes, column, method):
    sub = group[group.budget == method]
    sizes = np.sort(sub.N.unique())
    series = by_size(sub, sizes)
    index = series.status.isin(VALID)
    if method == "global":
        index = series.log10_cost.notna()
    ax.plot(sizes, series[column].where(index), ls=STYLES[method], color=COLORS[method],
            marker=MARKERS[method], ms=4.5, lw=1.8, label=NAMES[method], zorder=4)


def method_handles(methods=("global", "empirical", "cmi")):
    return [Line2D([], [], ls=STYLES[m], marker=MARKERS[m], lw=1.8, ms=4.5,
                   color=COLORS[m], label=NAMES[m]) for m in methods]


def status_key(statuses):
    return [Line2D([],[], color="#465463", ls="none", marker=STATUS_MARKERS[s], ms=5.5,
                   markerfacecolor="none" if s in ("loss","global") else "#465463",
                   label=STATUS_NAMES[s]) for s in STATUS_NAMES if s in statuses]


def outcome_strip(ax, group, sizes, fixed=None, widths=()):
    rows=[(NAMES[m] if m=="empirical" else "CMI", COLORS[m], group[group.budget==m])
          for m in METHODS]
    if fixed is not None:
        rows.extend((rf"Fixed $\ell={e:g}$", FIXED_COLOR, fixed[fixed.ell==e]) for e in widths)
    for y,(_,color,g) in enumerate(rows):
        for status, series in g.groupby("status"):
            ax.plot(series.N, np.full(len(series), y), marker=STATUS_MARKERS[status],
                    ls="none", ms=4.3, color=color,
                    markerfacecolor="none" if status in ("loss","global") else color)
    labels=["Measured" if text==NAMES["empirical"] else text for text,_,_ in rows]
    ax.set_yticks(np.arange(len(rows)),labels)
    ax.tick_params(axis="y",length=0,labelsize=8,pad=5)
    ax.spines[["top","left","right"]].set_visible(False)
    ax.set_ylim(len(rows)-.4,-.55)
    site_axis(ax,sizes)
    ax.set_xlabel("System size $N$ (sites)")


def fixed_widths(fixed):
    # Prefer widths giving feasible fixed-buffer schedules at several sizes.
    counts = fixed[fixed.status.isin(VALID)].groupby("ell").N.nunique().sort_values(ascending=False)
    return sorted(counts.head(3).index)


def cost_figure(selected, fixed):
    g, f = refined_primary(selected), primary(fixed)
    g = g[g.r.isin(FILLS)]
    f = f[f.r.isin(FILLS)]
    fixed_method = "empirical" if (f.budget == "empirical").any() else "cmi"
    f = f[f.budget == fixed_method]
    widths = fixed_widths(f)
    sizes = np.sort(f.N.unique())
    fig, axs = plt.subplots(2,3,figsize=(12.1,6.1),sharey="row",
                            gridspec_kw={"height_ratios":[5.3,1.9]},squeeze=False)
    fig.subplots_adjust(left=.09,right=.992,top=.80,bottom=.17,hspace=.08,wspace=.15)
    fixed_legend = []
    for col,r in enumerate(FILLS):
        group = g[g.r==r]
        ax = axs[0,col]
        for j,ell in enumerate(widths):
            v = by_size(f[(f.ell==ell)&(f.r==r)],sizes)
            ax.plot(sizes,v.log10_cost.where(v.status.isin(VALID)),lw=1.4,color=FIXED_COLOR,
                    ls=FIXED_STYLES[j],marker=".",ms=3,zorder=2)
            if col == 0:
                label = rf"Fixed $\ell={ell:g}$"
                fixed_legend.append(Line2D([],[],color=FIXED_COLOR,ls=FIXED_STYLES[j],label=label))
        for method in ("global", *METHODS):
            schedule_line(ax,group,sizes,"log10_cost",method)
        wins=group[group.status=="win"].groupby("budget").N.min()
        if wins.empty:
            ax.text(.045,.92,"No resolved local win",transform=ax.transAxes,
                    va="top",fontsize=9)
        else:
            ax.text(.045,.94,"First win in refined scan",transform=ax.transAxes,va="top",fontsize=9)
            for i,method in enumerate(METHODS):
                if method in wins:
                    label=f"{NAMES[method]}   $N={int(wins[method])}$"
                    ax.text(.045,.865-.075*i,label,transform=ax.transAxes,va="top",
                            color=COLORS[method],fontsize=8.5)
        site_axis(ax,sizes)
        panel_title(ax,r)
        tidy(ax)
        ax.tick_params(axis="x",labelbottom=False)
        outcome_strip(axs[1,col],group,sizes,f[f.r==r],widths)
    axs[0,0].set_ylabel(r"$\log_{10}$ purification-query cost proxy")
    fig.suptitle(r"Cost of modular evolution at $T=N$ and $\epsilon=10^{-3}$",
                 x=.09,y=.984,ha="left",fontsize=15)
    fig.legend(handles=method_handles()+fixed_legend,loc="upper left",bbox_to_anchor=(.084,.924),
               ncols=6,columnspacing=1.5)
    fig.legend(handles=status_key(set(g[g.budget.isin(METHODS)].status) | set(f[f.ell.isin(widths)].status)),loc="lower center",
               bbox_to_anchor=(.55,.008),ncols=5)
    save(fig,"fig3_modular_resources")


def ratio_figure(selected):
    fig,axs = plt.subplots(4,3,figsize=(12.1,7.3),sharey="row",
                           gridspec_kw={"height_ratios":[3.8,.8,3.8,.8]})
    fig.subplots_adjust(left=.10,right=.99,top=.82,bottom=.135,hspace=.22,wspace=.13)
    statuses=set()
    for i,time in enumerate(("N","1")):
        g = refined_primary(selected,time)
        g["ratio"] = g.log10_cost - g.log10_global
        sizes = np.sort(g.N.unique())
        statuses.update(g[g.budget.isin(METHODS)].status.unique())
        for col,r in enumerate(FILLS):
            ax=axs[2*i,col]
            group=g[g.r==r]
            tidy(ax)
            ax.axhline(0,color=COLORS["global"],ls=":",lw=1.1)
            for method in METHODS:
                schedule_line(ax,group,sizes,"ratio",method)
            site_axis(ax,sizes)
            ax.tick_params(axis="x",labelbottom=False)
            if i == 0:
                panel_title(ax,r)
            strip=axs[2*i+1,col]
            outcome_strip(strip,group,sizes)
            if i==0:
                strip.tick_params(axis="x",labelbottom=False)
                strip.set_xlabel("")
        axs[2*i,0].set_ylabel(f"$T={time}$\n"+r"$\log_{10}(Q_{\rm local}/Q_{\rm global})$")
    fig.suptitle(r"Cost relative to direct or sliced global simulation at $\epsilon=10^{-3}$",
                 x=.10,y=.986,ha="left",fontsize=15)
    fig.legend(handles=method_handles(METHODS),loc="upper left",bbox_to_anchor=(.094,.942),ncols=2)
    fig.legend(handles=status_key(statuses),loc="lower center",bbox_to_anchor=(.55,.005),ncols=5)
    save(fig,"resource_ratios")


def schedule_figure(selected):
    g=refined_primary(selected)
    g["budget_use"]=g.spatial/g.eps
    sizes=np.sort(g.N.unique())
    metrics=[("ell",r"Buffer $\ell$ (sites)"),("max_block","Largest block (sites)"),
             ("m",r"Step count $m$"),("budget_use",r"Budget used $mB/\epsilon$")]
    fills=[r for r in FILLS if g[(g.r==r)&g.budget.isin(METHODS)].status.isin(VALID).any()]
    fig,axs=plt.subplots(4,len(fills),squeeze=False,figsize=(3.8*len(fills)+1,8.4),sharey="row")
    fig.subplots_adjust(left=.11,right=.99,top=.865,bottom=.07,hspace=.23,wspace=.15)
    for row,(key,label) in enumerate(metrics):
        for col,r in enumerate(fills):
            ax=axs[row,col]
            for method in METHODS:
                schedule_line(ax,g[g.r==r],sizes,key,method)
            if key=="m":
                ax.set_yscale("log")
            elif key=="budget_use":
                ax.set_ylim(-.03,1.03)
            site_axis(ax,sizes)
            tidy(ax)
            if row==0:
                panel_title(ax,r)
            if row==3:
                ax.set_xlabel("System size $N$ (sites)")
            else:
                ax.tick_params(axis="x",labelbottom=False)
        axs[row,0].set_ylabel(label)
    fig.suptitle(r"Selected decompositions at $T=N$ and $\epsilon=10^{-3}$",
                 x=.11,y=.985,ha="left",fontsize=15)
    fig.legend(handles=method_handles(METHODS),loc="upper left",bbox_to_anchor=(.104,.945),ncols=2)
    save(fig,"resource_schedules")


def sensitivity_table(ax, data, parameter, values, rows, labels, column_labels):
    """Print signed log ratios on the grid, keeping categorical outcomes explicit."""
    ax.set(xlim=(-.5,len(values)-.5),ylim=(len(rows)-.5,-.5))
    ax.set_xticks(np.arange(len(values)),column_labels)
    ax.set_yticks(np.arange(len(rows)),labels)
    ax.tick_params(length=0,pad=7)
    ax.spines[:].set_visible(False)
    colors={"win":"#c6e4e3","loss":"#f7dcc7","infeasible":"#f1f2f3",
            "unresolved":"#e9e3ee","global":"#e2e6e8"}
    text={"infeasible":"×","unresolved":"?","global":"G"}
    statuses=set()
    for i,mask in enumerate(rows):
        series=data[mask].set_index(parameter)
        if series.index.duplicated().any():
            raise ValueError("Duplicate schedule in sensitivity panel")
        for j,param in enumerate(values):
            outcome="unsearched"
            value="–"
            if param in series.index:
                rec=series.loc[param]
                outcome=rec.status
                if outcome in VALID:
                    ratio=rec.log10_cost-rec.log10_global
                    value=(f"{ratio:+.2g}" if abs(ratio)<1 else f"{ratio:+.1f}").replace("-","−")
                else:
                    value=text[outcome]
            statuses.add(outcome)
            ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,color=colors.get(outcome,"white"),
                                       ec="white",lw=1))
            ax.text(j,i,value,ha="center",va="center",fontsize=9)
    return statuses


def sensitivity_figure(selected):
    g=selected[(selected.N==256)&(selected["T"]==selected.N)&(selected.factor==1)&
               (selected.cutoff==1)&(selected.policy=="residual")&selected.budget.isin(METHODS)]
    fill=g[g.eps==.001]
    prec=g[g.r.isin(FILLS)]
    rs=np.sort(fill.r.unique())[::-1]
    eps=np.sort(prec.eps.unique())[::-1]
    fig,(a,b)=plt.subplots(2,1,figsize=(10.2,5.6),gridspec_kw={"height_ratios":[2,6]})
    fig.subplots_adjust(left=.18,right=.99,top=.79,bottom=.17,hspace=.90)
    a.set_title(r"Initial filling at $\epsilon=10^{-3}$",loc="left",pad=6)
    b.set_title("Coherent error tolerance",loc="left",pad=6)
    st=sensitivity_table(a,fill,"r",rs,[fill.budget==m for m in METHODS],
                         [NAMES[m] for m in METHODS],[f"{r:g}" for r in rs])
    rows,labels=[],[]
    for r in FILLS:
        for m in METHODS:
            rows.append((prec.budget==m)&(prec.r==r))
            labels.append(f"$r={r:g}$   {NAMES[m]}")
    st.update(sensitivity_table(b,prec,"eps",eps,rows,labels,
                                [rf"$10^{{{np.log10(e):g}}}$" for e in eps]))
    descriptions={"infeasible":"×  Infeasible","unresolved":"?  Unresolved",
                  "global":"G  Global fallback","unsearched":"–  Outside search"}
    legend="        ".join(descriptions[s] for s in descriptions if s in st)
    fig.text(.18,.035,legend,fontsize=9)
    fig.suptitle(r"Filling and precision dependence at $T=N=256$",x=.18,y=.985,
                 ha="left",fontsize=15)
    fig.text(.18,.898,r"Entries give $\log_{10}(Q_{\rm local}/Q_{\rm global})$.",
             fontsize=10)
    save(fig,"resource_sensitivity")


def validation_figure():
    small=pd.read_csv(DATA/"short_step.csv")
    circuit=pd.read_csv(DATA/"schedule_validation.csv")
    small=small[(small.a==14)&(small.ell==8)&(small.c==43)&(small["T"]==1)&
                (small.error>small.error_floor)]
    circuit=circuit[(circuit.actual>circuit.actual_floor)&circuit.all_cuts_resolved]
    fig,(a,b)=plt.subplots(1,2,figsize=(9.5,4.1),layout="constrained")
    for (r,g),color in zip(small.groupby("r"),("#68466d","#176a84","#b86427")):
        g=g.sort_values("m")
        a.plot(g.m,g.m_error,color=color,marker="o",ms=3.5,label=f"$r={r:g}$")
        a.plot(g.m,g.T_slope,color=color,ls=":",lw=1.2)
    a.set(xscale="log",yscale="log",xlabel=r"Number of steps $m$",
          ylabel=r"Accumulated single-cut estimate $mE(T/m)$")
    a.set_title(r"$T=1$, triplet $(14,8,43)$",loc="left",pad=9)
    h,l=a.get_legend_handles_labels()
    a.legend(h+[Line2D([],[],color="0.3",ls=":")],l+[r"Wick limit $Tv$"])
    for method,metric in [("empirical","m_sum_measured"),("cmi","m_sum_cmi")]:
        b.scatter(circuit.actual,circuit[metric],marker=MARKERS[method],s=25,
                  edgecolor=COLORS[method],facecolor="none",label=NAMES[method],zorder=3)
    span=[circuit.actual.min()*.7, circuit.actual.max()*1.4]
    b.plot(span,span,ls="--",color="0.45",lw=.9,label="Equality")
    b.axhline(.001,color="0.40",ls=":",lw=.9)
    b.axvline(.001,color="0.40",ls=":",lw=.9)
    b.text(.98,.001," $10^{-3}$",transform=b.get_yaxis_transform(),ha="right",va="bottom",
           color="0.40",fontsize=8)
    b.set(xscale="log",yscale="log",xlabel="Ideal full spatial circuit error",
          ylabel=r"Accumulated patch budget $mB$")
    b.set_title("Finite-chain circuit comparisons",loc="left",pad=9)
    b.legend(loc="upper left")
    for ax in [a,b]:
        tidy(ax)
    save(fig,"resource_validation")


def dark_figure():
    """The wide two-slab stress test is distinct from the optimized grid."""
    base = pd.read_csv(DATA/"dark_mode.csv").rename(columns={
        "m_sum_measured":"spatial", "m_sum_cmi":"cmi", "error":"full_error",
        "m_sum_floors":"spatial_floor"})
    extra = pd.read_csv(DATA/"dark_extended.csv")
    data = pd.concat([base, extra]).drop_duplicates(["N","T"]).sort_values("N")
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.8))
    fig.subplots_adjust(left=.085,right=.98,top=.78,bottom=.17,wspace=.21)
    for ax, unit in zip(axes, (True,False)):
        tab = data[(data["T"]==1)==unit]
        ax.set_xscale("log",base=2)
        ax.set_yscale("log")
        ax.set_xlim(54,4300)
        ax.set_ylim((3.4e-4, .58) if unit else (5e-4,900))
        ax.set_xticks([64,128,256,512,1024,2048,3200],
                      ["64","128","256","512","1,024","2,048","3,200"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(axis='x', labelsize=8.5)
        ax.set_xlabel("System size $N$ (sites)")
        tidy(ax)
        ax.axhline(.001, color="#687981",ls=":",lw=1.25)
        ax.text(.02,.0012,"Tolerance",transform=ax.get_yaxis_transform(),color="#51636f",fontsize=8)
        for field, method, label in [("cmi","cmi","CMI budget"),
                                    ("spatial","empirical","Measured budget + guard"),
                                    ("full_error","global","Ideal circuit error")]:
            series = tab.dropna(subset=[field])
            y = series[field]
            if field=="spatial":
                y = y + series.spatial_floor
            ax.plot(series.N,y,color=COLORS[method],marker=MARKERS[method],
                    ls=STYLES[method],ms=4.6,lw=1.7,label=label)
        ax.set_title(r"$T=1,\ m=32$" if unit else r"$T=N,\ m=N$",loc="left",pad=8)
    axes[0].set_ylabel("Coherent error or accumulated budget")
    axes[0].annotate("Below tolerance at 3,200", (3200,.00097515),
                     xytext=(750,.011),fontsize=8.5,color=COLORS["empirical"],
                     arrowprops=dict(arrowstyle="->",color=COLORS["empirical"]))
    axes[1].text(.96,.14,"No pass at these steps",ha="right",transform=axes[1].transAxes)
    fig.suptitle(r"Dark mode with two slabs and the widest buffer   ($r=0$)",
                 x=.085,y=.993,ha="left",fontsize=14)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper left",
               bbox_to_anchor=(.075,.923),ncols=3)
    save(fig,"resource_dark")


def main():
    plt.rcParams.update({"font.size":9.5,"legend.fontsize":9.5,"legend.frameon":False,
                         "axes.titlesize":11,"axes.labelsize":10,"axes.edgecolor":"#84939a",
                         "axes.labelcolor":"#24343d","text.color":"#24343d",
                         "xtick.color":"#344650","ytick.color":"#344650",
                         "pdf.fonttype":42,"lines.solid_capstyle":"round"})
    selected,fixed=read_tables()
    cost_figure(selected,fixed)
    ratio_figure(selected)
    schedule_figure(selected)
    sensitivity_figure(selected)
    validation_figure()
    dark_figure()


if __name__ == "__main__":
    main()
