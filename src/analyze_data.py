import numpy as np
import pandas as pd
from scipy import optimize, stats
import config as cfg
import argparse
from pathlib import Path

UGM3_PER_PPB={"O3": 48.0/24.45, "NO2": 46.01/24.45} # ug/m3 per ppb at 25 C, 1013.25 hPa
COMPARE_VARS={"PM2.5": "greater", "O3": "less", "NO2": "greater", "OX_ppb": "two-sided"}
FIT_VARS=["PM2.5", "O3"]
CORR_POLLS=["PM2.5", "O3", "NO2"]
CORR_DRIVERS=["TEMP", "WSPM", "DEWP", "PRES", "RAIN"]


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

def seasonal_model(t, c0, b, amp, phi): # evaluate linear trend plus annual sinusoid with period config.PERIOD_DAYS
    return c0+b*t+amp*np.sin(2.0*np.pi*t/cfg.PERIOD_DAYS+phi)

def initial_guess(t, y): # solve linearized sin/cos regression via lstsq to seed nonlinear curve_fit
    w=2.0*np.pi/cfg.PERIOD_DAYS
    (c0, b, a, c), *_=np.linalg.lstsq(np.column_stack([np.ones_like(t), t, np.sin(w*t), np.cos(w*t)]), y, rcond=None)
    return [c0, b, float(np.hypot(a, c)), float(np.arctan2(c, a))]

def fit_seasonal(t, y): # fit seasonal_model via curve_fit, normalize A>0 and phase in [-pi,pi), compute peak date
    t, y=np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    ok=np.isfinite(t)&np.isfinite(y)
    t, y=t[ok], y[ok]
    popt, pcov=optimize.curve_fit(seasonal_model, t, y, p0=initial_guess(t, y), maxfev=20000)
    perr=np.sqrt(np.diag(pcov))
    c0, b, amp, phi=popt
    if amp<0:
        amp, phi=-amp, phi+np.pi
    phi=(phi+np.pi)%(2.0*np.pi)-np.pi
    ss_res=float(np.sum((y-seasonal_model(t, c0, b, amp, phi))**2))
    ss_tot=float(np.sum((y-y.mean())**2))
    peak_offset=((np.pi/2.0-phi)/(2.0*np.pi)*cfg.PERIOD_DAYS)%cfg.PERIOD_DAYS
    peak_date=pd.Timestamp(cfg.T0)+pd.Timedelta(days=float(peak_offset))
    return {
        "n": t.size, "c0": c0, "c0_err": perr[0],
        "trend_per_year": b*cfg.PERIOD_DAYS, "trend_per_year_err": perr[1]*cfg.PERIOD_DAYS,
        "amplitude": amp, "amplitude_err": perr[2], "phase": phi, "phase_err": perr[3],
        "peak_doy": int(peak_date.dayofyear), "peak_doy_err": perr[3]*cfg.PERIOD_DAYS/(2.0*np.pi),
        "peak_date": peak_date.strftime("%d %b"), "r2": 1.0-ss_res/ss_tot, "rmse": float(np.sqrt(ss_res/t.size)),
    }

def monthly_means(daily, cols): # compute calendar-month averages timestamped at mid-month (day 15)
    out=daily.groupby(daily["date"].dt.to_period("M"))[cols].mean().reset_index()
    out["date"]=out["date"].dt.to_timestamp()+pd.Timedelta(days=14)
    return out

def days_since_t0(dates): # convert date series to float days elapsed since config.T0
    return ((pd.to_datetime(dates)-pd.Timestamp(cfg.T0))/pd.Timedelta(days=1)).to_numpy(dtype=float)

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

def run_seasonal_fits(gd): # fit daily and monthly group sinusoids; return (params_df, daily_curves_df)
    params, curves=[], []
    for g in cfg.GROUPS:
        sub=gd[gd["group"]==g]
        t_d=days_since_t0(sub["date"])
        mon=monthly_means(sub, FIT_VARS)
        t_m=days_since_t0(mon["date"])
        for v in FIT_VARS:
            r=fit_seasonal(t_d, sub[v].to_numpy())
            params.append({"level": "group", "group": g, "variable": v, **r})
            fit=seasonal_model(t_d, r["c0"], r["trend_per_year"]/cfg.PERIOD_DAYS, r["amplitude"], r["phase"])
            curves.append(pd.DataFrame({"date": sub["date"].to_numpy(), "group": g, "variable": v, "observed": sub[v].to_numpy(), "fitted": fit}))
            params.append({"level": "group_monthly", "group": g, "variable": v, **fit_seasonal(t_m, mon[v].to_numpy())})
    return pd.DataFrame(params), pd.concat(curves, ignore_index=True)

def run_correlations(gd): # compute Spearman rank correlations for ALL, DJF, and JJA with Bonferroni flag
    rows=[]
    for g in cfg.GROUPS:
        gs=gd[gd["group"]==g]
        for s in cfg.CORR_SEASONS:
            sub=gs if s=="ALL" else gs[gs["season"]==s]
            for pol in CORR_POLLS:
                for drv in CORR_DRIVERS:
                    x, y=sub[pol].to_numpy(float), sub[drv].to_numpy(float)
                    ok=np.isfinite(x)&np.isfinite(y)
                    sr=stats.spearmanr(x[ok], y[ok])
                    rows.append({"group": g, "season": s, "pollutant": pol, "driver": drv, "n": int(ok.sum()), "spearman_r": float(sr.statistic), "spearman_p": float(sr.pvalue)})
    out=pd.DataFrame(rows)
    out["n_tests"]=len(out)
    out["significant_bonferroni"]=out["spearman_p"]<cfg.ALPHA/len(out)
    return out

def main(argv=None): # CLI entry point: compute group means, tests, seasonal fits, and correlations
    p=argparse.ArgumentParser(description="Run statistical tests, curve fits, and Spearman correlations.")
    p.add_argument("--results-dir", type=Path, default=cfg.RESULTS_DIR)
    args=p.parse_args(argv)
    inter, tabs=args.results_dir/"intermediate", args.results_dir/"tables"
    tabs.mkdir(parents=True, exist_ok=True)
    st_daily=add_ox(pd.read_csv(inter/"daily_station_means.csv", parse_dates=["date"]))
    gd=group_daily_means(st_daily)
    print(f"[analyze] {gd['date'].nunique()} days x {gd['group'].nunique()} groups")
    run_normality(gd).to_csv(tabs/"normality_tests.csv", index=False)
    run_comparisons(gd).to_csv(tabs/"group_comparison_tests.csv", index=False)
    params, curves=run_seasonal_fits(gd)
    params.to_csv(tabs/"seasonal_fit_params.csv", index=False)
    curves.to_csv(inter/"seasonal_fit_curves.csv", index=False)
    run_correlations(gd).to_csv(tabs/"correlations.csv", index=False)
    print("[analyze] done")

if __name__=="__main__":
    main()