import numpy as np
import pandas as pd
import pytest
import clean_data as cd
import analyze_data as ad
import config as cfg
#Focused pytest unit and integration suite for the Beijing air quality pipeline.
HEADER='"No","year","month","day","hour","PM2.5","PM10","SO2","NO2","CO","O3","TEMP","PRES","DEWP","RAIN","wd","WSPM","station"'

def write_csv(path, station, n_hours=6, na_row=1): # write synthetic PRSA CSV with NA tokens on na_row
    rows=[HEADER]
    for i in range(n_hours):
        if i==na_row:
            rows.append(f'{i+1},2013,3,1,{i},NA,NA,3,NA,300,NA,NA,1024.5,-21.4,0,NA,NA,"{station}"')
        else:
            rows.append(f'{i+1},2013,3,1,{i},{10+i},{20+i},3,17,300,89,{-0.5+i},1024.5,-21.4,0,"NNW",{1.0+i},"{station}"')
    path.write_text("\n".join(rows)+"\n", encoding="utf-8")
    return path

def hourly_df(temp, pm, station="Dongsi"): # build synthetic hourly DataFrame for cleaning tests
    n=len(temp)
    df=pd.DataFrame({"station": station, "datetime": pd.date_range("2013-03-01", periods=n, freq="h"), **{c: np.ones(n) for c in cfg.NUMERIC_COLS}})
    df["TEMP"], df["PM2.5"]=temp, pm
    return df

def test_na_parsing(tmp_path): # verify NA tokens parse to NaN while valid numbers stay numeric
    df=cd.load_station(write_csv(tmp_path/"PRSA_Data_Dongsi.csv", "Dongsi"))
    assert len(df)==6 and df["PM2.5"].dtype.kind=="f"
    assert np.isnan(df.loc[1, "PM2.5"]) and np.isnan(df.loc[1, "TEMP"]) and pd.isna(df.loc[1, "wd"])
    assert df.loc[0, "PM2.5"]==10 and df.loc[3, "datetime"]==pd.Timestamp("2013-03-01 03:00")

def test_merge_stations(tmp_path): # verify multi station merge assigns groups sorts chronologically keeps NAs
    write_csv(tmp_path/"x.csv", "Dongsi")
    write_csv(tmp_path/"y.csv", "Dingling")
    merged=cd.load_all(tmp_path)
    assert len(merged)==12 and set(merged["group"])=={"urban", "suburban"}
    assert merged.loc[merged["station"]=="Dongsi", "group"].eq("urban").all()
    assert all(sub["datetime"].is_monotonic_increasing for _, sub in merged.groupby("station"))
    assert int(merged["PM2.5"].isna().sum())==2

def test_duplicate_rows_raise(tmp_path): # verify duplicated (station, datetime) rows trigger ValueError
    write_csv(tmp_path/"x.csv", "Dongsi")
    write_csv(tmp_path/"y.csv", "Dongsi")
    with pytest.raises(ValueError, match="Duplicated"):
        cd.load_all(tmp_path)

def test_flag_nonphysical(): # verify negative pollutants/wind become NaN while negative temperatures remain valid
    df=hourly_df([-5.0, 2.0, 3.0], [5.0, -1.0, 7.0])
    df.loc[2, "WSPM"]=-0.5
    out, n=cd.flag_nonphysical(df)
    assert n==2 and np.isnan(out.loc[1, "PM2.5"]) and np.isnan(out.loc[2, "WSPM"])
    assert out.loc[0, "TEMP"]==-5.0

def test_interp_meteo(): # verify <=3h meteo gaps interpolate, longer gaps remain NaN, pollutants untouched
    temp=[0.0, np.nan, np.nan, 3.0, 4.0]+[np.nan]*5+[10.0]
    out, filled=cd.interp_meteo(hourly_df(temp, [np.nan]*len(temp)), limit=3)
    out=out.sort_values("datetime").reset_index(drop=True)
    assert out.loc[1, "TEMP"]==pytest.approx(1.0) and out.loc[2, "TEMP"]==pytest.approx(2.0)
    assert out["TEMP"].isna().sum()>0 and out["PM2.5"].isna().all() and filled>=2

def test_daily_means(): # verify 18h coverage threshold, group label, and RAIN daily total conversion
    pm=np.full(48, 10.0)
    pm[24:31]=np.nan
    df=hourly_df(np.zeros(48), pm)
    df["RAIN"]=0.5
    daily=cd.daily_means(df, min_h=18)
    assert daily.loc[0, "PM2.5"]==pytest.approx(10.0) and np.isnan(daily.loc[1, "PM2.5"])
    assert daily.loc[0, "RAIN"]==pytest.approx(12.0) and daily.loc[0, "group"]=="urban"

def test_fit_recovers_params(): # verify curve_fit + lstsq initial guess recovers noisy sinusoid parameters within 3 sigma
    t=np.arange(0, 4*365, dtype=float)
    y=ad.seasonal_model(t, 80.0, -0.01, 25.0, 1.2)+10.0*np.random.default_rng(0).standard_normal(t.size)
    res=ad.fit_seasonal(t, y)
    assert res["n"]==t.size and 0.0<res["r2"]<1.0 and res["rmse"]==pytest.approx(10.0, rel=0.1)
    assert abs(res["amplitude"]-25.0)<3*res["amplitude_err"] and abs(res["phase"]-1.2)<3*res["phase_err"]
    assert abs(res["trend_per_year"]-(-0.01*cfg.PERIOD_DAYS))<3*res["trend_per_year_err"]

def test_fit_sign_and_phase(): # verify negative fitted amplitude flips to A>0 with phase wrapped into [-pi, pi)
    t=np.arange(0, 730, dtype=float)
    y=ad.seasonal_model(t, 50.0, 0.0, -10.0, 0.3)+1e-3*np.random.default_rng(4).standard_normal(t.size)
    res=ad.fit_seasonal(t, y)
    assert res["amplitude"]==pytest.approx(10.0, rel=1e-4) and -np.pi<=res["phase"]<np.pi
    assert res["phase"]==pytest.approx(0.3-np.pi, abs=1e-4)

def test_fit_peak_date(): # verify phi=pi/2 places annual peak at T0 (1 March) with R^2 near 1
    t=np.arange(0, 730, dtype=float)
    y=ad.seasonal_model(t, 0.0, 0.0, 5.0, np.pi/2.0)+1e-3*np.random.default_rng(5).standard_normal(t.size)
    res=ad.fit_seasonal(t, y)
    assert res["peak_date"] in ("28 Feb", "01 Mar") and res["r2"]==pytest.approx(1.0)

def test_normality(): # verify Shapiro-Wilk separates Gaussian from right-skewed exponential samples
    rng=np.random.default_rng(1)
    assert ad.normality_test(rng.normal(size=1000))["p_value"]>0.01
    assert ad.normality_test(rng.exponential(size=1000))["p_value"]<1e-6

def test_block_bootstrap(): # verify moving-block bootstrap is deterministic, covers true mean, and estimates SE
    d=5.0+np.random.default_rng(2).normal(size=1000)
    r1, r2=ad.block_boot_ci(d), ad.block_boot_ci(d)
    assert r1==r2 and r1[1]<5.0<r1[2] and r1[0]==pytest.approx(1.0/np.sqrt(1000), rel=0.25)

def test_compare_groups(): # verify compare_groups detects positive shift in mean, relative diff, MWU, and Wilcoxon
    sub=np.random.default_rng(3).lognormal(4.0, 0.5, size=500)
    res=ad.compare_groups(sub*1.2, sub, alt="greater")
    assert res["mean_diff"]>0 and res["diff_ci_low"]>0 and res["wilcoxon_p"]<1e-10 and res["mannwhitney_p"]<1e-4
    assert res["rel_diff_pct"]==pytest.approx(20.0, rel=1e-6)

def test_total_oxidant(): # verify Ox=O3+NO2 unit conversion from ug/m3 to ppb
    df=pd.DataFrame({"O3": [ad.UGM3_PER_PPB["O3"]*10], "NO2": [ad.UGM3_PER_PPB["NO2"]*5]})
    assert ad.add_ox(df)["OX_ppb"].iloc[0]==pytest.approx(15.0)

def test_group_daily_means(): # verify 50% station-coverage requirement and meteorological season assignment
    daily=pd.DataFrame({"station": cfg.SUBURBAN, "group": "suburban", "date": pd.Timestamp("2013-03-01"), "PM2.5": [10.0, 20.0, np.nan, np.nan], "O3": [10.0, np.nan, np.nan, np.nan]})
    g=ad.group_daily_means(daily, min_frac=0.5)
    assert g.loc[0, "PM2.5"]==pytest.approx(15.0) and np.isnan(g.loc[0, "O3"]) and g.loc[0, "season"]=="MAM"

def test_real_na_count(): # integration test verifying parsed NaN count matches raw ,NA tokens in PRSA CSV
    path=sorted(cfg.DATA_DIR.glob("*.csv"))[0]
    df=cd.load_station(path)
    raw_na=sum(line.count(",NA") for line in path.read_text(encoding="utf-8").splitlines()[1:])
    assert len(df)==35064 and int(df[cfg.NUMERIC_COLS+["wd"]].isna().sum().sum())==raw_na