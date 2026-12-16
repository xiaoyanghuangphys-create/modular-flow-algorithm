"""Match resolved integral CMI and modular errors; retain fit windows and residuals."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/newsom_levin"
FIXED = [.05, .2, .5, 1., 2.]
KEY = ["u", "r", "a", "ell", "c"]


def observations():
    cmi = pd.read_csv(DATA / "cmi_integral.csv", float_precision="round_trip")
    cmi = cmi.loc[(cmi.ok == 1) & (cmi.eta > 0)].drop_duplicates(KEY)
    flow = pd.read_csv(DATA / "flow.csv", float_precision="round_trip")
    flow = flow.loc[flow.error_ok == 1].merge(cmi[KEY + ["eta"]], on=KEY, validate="many_to_one")
    root_eta = np.sqrt(flow.eta)
    kappa = np.sinh(np.pi * flow.t) / np.pi
    flow["candidate"] = kappa * root_eta
    flow["bound"] = np.minimum(2, flow.candidate * (2 + np.sqrt(2 * (
        np.log(4) + np.minimum(flow.a, flow.c) * np.log(2) - np.log(flow.eta)))))
    flow["error_over_root_eta"] = flow.error / root_eta
    flow["slope_over_root_eta"] = flow.slope / root_eta
    flow["error_over_bound"] = flow.error / flow.bound
    flow["error_over_candidate"] = flow.error / flow.candidate
    return cmi, flow


def fit(frame, metric, model, label, info):
    x = frame.ell.to_numpy()
    y = np.log(frame[metric].to_numpy())
    cols = {"power": [-np.log(x)], "power_corrected": [-np.log(x), 1/x],
            "exp": [-x], "exp_power": [-x, -np.log(x)]}[model]
    design = np.column_stack([np.ones(len(x)), *cols])
    if len(x) <= design.shape[1]:
        return []
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    residual = y - design @ beta
    return [dict(**info, metric=metric, model=model, window=label,
                 n=len(x), ell_lo=x.min(), ell_hi=x.max(),
                 log_amp=beta[0], exponent=beta[1] if model.startswith("power") else np.nan,
                 rate=beta[1] if model.startswith("exp") else np.nan,
                 correction=beta[2] if len(beta) == 3 else np.nan,
                 rms_log_resid=np.sqrt(np.mean(residual**2)), max_log_resid=max(abs(residual)),
                 widths=" ".join(str(i) for i in x),
                 log_residuals=" ".join(f"{v:.6g}" for v in residual))]


def scaled(df):
    return df[(df.a == df.ell) & (df.c == df.ell)]


def ratio_models(flow):
    """Compare equally weighted deterministic residuals in log(E/sqrt(eta))."""
    rows = []
    for (u, r, geom, t), group in flow.groupby(["u", "r", "geometry", "t"]):
        q = np.arccosh(1 - np.log1p(-2*r)/u)
        windows = [(f"ell>={lo}", group.ell >= lo) for lo in (32, 64, 96)]
        if r > 0:
            windows = [(f"{lo}<=q*ell<=25", group.ell.between(lo/q, 25/q))
                       for lo in (2, 4, 6)]
        for window, mask in windows:
            g = group[mask].sort_values("ell")
            if len(g) < 4:
                continue
            x, y = g.ell.to_numpy(), np.log(g.error_over_root_eta)
            models = {"constant": [], "constant_plus_1/ell": [1/x],
                      "power": [-np.log(x)], "log_power": [-np.log(np.log(x))],
                      "power_plus_1/ell": [-np.log(x), 1/x]}
            for model, columns in models.items():
                design = np.column_stack([np.ones(len(x)), *columns])
                beta, *_ = np.linalg.lstsq(design, y, rcond=None)
                residual = y - design @ beta
                rows.append(dict(u=u,r=r,geometry=geom,t=t,window=window,model=model,
                                 ell_lo=x.min(),ell_hi=x.max(),n=len(x),intercept=beta[0],
                                 coefficient=beta[1] if len(beta)>1 else np.nan,
                                 correction=beta[2] if len(beta)>2 else np.nan,
                                 rms_log_resid=np.sqrt(np.mean(residual**2)),
                                 max_log_resid=max(abs(residual))))
    pd.DataFrame(rows).to_csv(DATA / "ratio_fits.csv", index=False)


def main():
    cmi, flow = observations()
    cols = ["u","r","a","ell","c","t","geometry","eta","candidate","bound",
            "error_over_root_eta","slope_over_root_eta","error_over_bound","error_over_candidate"]
    flow[cols].to_csv(DATA / "ratios.csv", index=False)
    flow = flow[flow.t.isin(FIXED)]
    ratio_models(flow)
    fits, slopes = [], []

    def add_series(group, metric, info, widths, models):
        group = group.sort_values("ell")
        for label, mask in widths(group.ell):
            for model in models:
                fits.extend(fit(group.loc[mask], metric, model, label, info))
        x, y = group.ell.to_numpy(), np.log(group[metric].to_numpy())
        for xl, xh, p, inv_xi in zip(x[:-1], x[1:], -np.diff(y)/np.diff(np.log(x)),
                                      -np.diff(y)/np.diff(x)):
            slopes.append(dict(**info, metric=metric, ell_lo=xl, ell_hi=xh,
                               p_eff=p, inverse_xi_eff=inv_xi))

    def algebraic_windows(x):
        return [(f"ell>={lo}", x >= lo) for lo in (16, 32, 64, 96)]

    for geom, endpoints in [("scaled",None),("fixed_1_1",(1,1)),("fixed_4_4",(4,4)),
                            ("fixed_8_8",(8,8)),("fixed_2_5",(2,5))]:
        g = cmi[cmi.r == 0]
        g = scaled(g) if endpoints is None else g[(g.a == endpoints[0]) & (g.c == endpoints[1])]
        for u, group in g.groupby("u"):
            info = dict(geometry=geom, u=u,r=0,t=np.nan)
            add_series(group, "eta", info, algebraic_windows, ["power","power_corrected"])
        g = flow[(flow.r == 0) & (flow.geometry == geom)]
        for (u,t),group in g.groupby(["u","t"]):
            info = dict(geometry=geom, u=u,r=0,t=t)
            add_series(group, "error", info, algebraic_windows, ["power","power_corrected"])

    for (u,r,t), group in flow[(flow.r>0) & (flow.geometry=="scaled")].groupby(["u","r","t"]):
        mass = np.arccosh(1 - np.log1p(-2*r)/u)
        def massive_windows(x):
            return [(f"{lo}<=q*ell<=14", (x*mass >= lo) & (x*mass <= 14)) for lo in (1,2,3,4)]
        info = dict(geometry="scaled", u=u,r=r,t=t)
        for metric in ["eta","error"]:
            add_series(group, metric, info, massive_windows, ["exp","exp_power"])

    pd.DataFrame(fits).to_csv(DATA / "fits.csv", index=False)
    pd.DataFrame(slopes).to_csv(DATA / "local_slopes.csv", index=False)


if __name__ == "__main__":
    main()
