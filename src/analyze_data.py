import numpy as np
import pandas as pd
from scipy import stats
import config as cfg

UGM3_PER_PPB={"O3": 48.0/24.45, "NO2": 46.01/24.45} # ug/m3 per ppb at 25 C, 1013.25 hPa
COMPARE_VARS={"PM2.5": "greater", "O3": "less", "NO2": "greater", "OX_ppb": "two-sided"}
FIT_VARS=["PM2.5", "O3"]

def add_ox(daily): # add total oxidant Ox=O3+NO2 in ppb to separate NO titration from O3 production
    out=daily.copy()
    out["OX_ppb"]=out["O3"]/UGM3_PER_PPB["O3"]+out["NO2"]/UGM3_PER_PPB["NO2"]
    return out                 

def block_boot_ci(d, n_boot=cfg.N_BOOT, block=cfg.BLOCK_DAYS, alpha=cfg.ALPHA, seed=cfg.SEED): # vectorized moving-block bootstrap SE and CI preserving autocorrelation
    d=np.asarray(d, dtype=float)
    n=d.size
    block=min(block, n)
    starts=np.random.default_rng(seed).integers(0, n-block+1, size=(n_boot, int(np.ceil(n/block))))
    idx=(starts[:, :, None]+np.arange(block)).reshape(n_boot, -1)[:, :n]
    means=d[idx].mean(axis=1)
    lo, hi=np.percentile(means, [50.0*alpha, 100.0-50.0*alpha])
    return float(means.std(ddof=1)), float(lo), float(hi)

def compare_groups(urb, sub, alt="two-sided"): # run Mann-Whitney U, paired Wilcoxon, and block-bootstrap CI on paired days
    urb, sub=np.asarray(urb, dtype=float), np.asarray(sub, dtype=float)
    diff=urb-sub
    se, lo, hi=block_boot_ci(diff)
    mwu=stats.mannwhitneyu(urb, sub, alternative=alt)
    wil=stats.wilcoxon(diff, alternative=alt)
    return {
        "n_days": diff.size, "mean_urban": urb.mean(), "std_urban": urb.std(ddof=1),
        "mean_suburban": sub.mean(), "std_suburban": sub.std(ddof=1),
        "mean_diff": diff.mean(), "diff_se_boot": se, "diff_ci_low": lo, "diff_ci_high": hi,
        "rel_diff_pct": 100.0*diff.mean()/sub.mean(), "alternative": alt,
        "mannwhitney_U": float(mwu.statistic), "mannwhitney_p": float(mwu.pvalue),
        "wilcoxon_W": float(wil.statistic), "wilcoxon_p": float(wil.pvalue),
    }         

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

def run_comparisons(gd): # run urban vs suburban tests across ALL days and each meteorological season
    rows=[]
    for v, alt in COMPARE_VARS.items():
        wide=gd.pivot(index="date", columns="group", values=v)[cfg.GROUPS].dropna()
        wide["season"]=wide.index.month.map(cfg.SEASONS)
        for s, sub in [("ALL", wide)]+[(k, wide[wide["season"]==k]) for k in cfg.SEASON_ORDER]:
            rows.append({"variable": v, "season": s, **compare_groups(sub["urban"], sub["suburban"], alt)})
    return pd.DataFrame(rows)