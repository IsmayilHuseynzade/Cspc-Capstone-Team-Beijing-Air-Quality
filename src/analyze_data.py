import numpy as np
import pandas as pd
from scipy import stats
import config as cfg

UGM3_PER_PPB={"O3": 48.0/24.45, "NO2": 46.01/24.45} # ug/m3 per ppb at 25 C, 1013.25 hPa
FIT_VARS=["PM2.5", "O3"]

def add_ox(daily): # add total oxidant Ox=O3+NO2 in ppb to separate NO titration from O3 production
    out=daily.copy()
    out["OX_ppb"]=out["O3"]/UGM3_PER_PPB["O3"]+out["NO2"]/UGM3_PER_PPB["NO2"]
    return out                          

def group_daily_means(daily, min_frac=cfg.MIN_STATION_FRAC): # average daily station means per group when >=min_frac report
    cols=[c for c in daily.columns if c not in ("station", "group", "date")]
    n_st=daily.groupby("group")["station"].nunique()
    grp=daily.groupby(["group", "date"])[cols]
    means, counts=grp.mean(), grp.count()
    req=np.ceil(min_frac*n_st.reindex(means.index.get_level_values("group")).to_numpy())
    means=means.where(counts.to_numpy()>=req[:, None]).reset_index()
    means["season"]=means["date"].dt.month.map(cfg.SEASONS)
    return means

def normality_test(x): # run Shapiro-Wilk test on finite sample values and return n, W, p_value
    x=np.asarray(x, dtype=float)
    x=x[np.isfinite(x)]
    w, p=stats.shapiro(x)
    return {"n": x.size, "W": float(w), "p_value": float(p)}

def run_normality(gd): # apply Shapiro-Wilk to raw and log-transformed urban/suburban PM2.5 and O3
    rows=[]
    for g in cfg.GROUPS:
        sub=gd[gd["group"]==g]
        for v in FIT_VARS:
            x=sub[v].dropna().to_numpy()
            for tr, vals in (("raw", x), ("log", np.log(x[x>0]))):
                rows.append({"group": g, "variable": v, "transform": tr, **normality_test(vals)})
    return pd.DataFrame(rows)
