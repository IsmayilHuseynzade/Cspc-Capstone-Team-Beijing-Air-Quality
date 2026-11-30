
#stage 1: load,clean 12 csv data tables
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import config as cfg


def find_csvs(data_dir): #  return sroted raw csv paths in data dir,raising if empty
    files=sorted(Path(data_dir).glob("*.csv"))
    if not  files:
          raise FileNotFoundError(f"No CSV files in {Path(data_dir).resolve()}")
    return files

def load_station(path):# read one  CSV,  NA tokens, enforce numeric dtypes, build datetime
    df=pd.read_csv(path,na_values=cfg.NA_TOKENS,keep_default_na=False)  
    df.columns=[c.strip().strip('"') for c in df.columns]
   
    missing=set(cfg.COLUMNS)-set(df.columns)
    if missing:
       raise ValueError(f"{Path(path).name}:  missing columns {sorted(missing)}")
   
    df[cfg.NUMERIC_COLS]=df[cfg.NUMERIC_COLS].apply(pd.to_numeric, errors="coerce")
    df["wd"]=df["wd"].replace("", np.nan)
    df["station"]=df["station"].astype(str).str.strip()
    df=df[cfg.COLUMNS].copy()
    df["datetime"]=pd.to_datetime(df[["year", "month", "day", "hour"]])
   
    return df


def load_all(data_dir): # load and merge all station csvs, attach group labels, check uniqueness, sort
    merged=pd.concat([load_station(p) for p in find_csvs(data_dir)], ignore_index=True)
    unknown=set(merged["station"])-set(cfg.STATION_GROUP)
   
    if unknown:
        raise ValueError(f"Unknown stations: {sorted(unknown)}")
    merged["group"]=merged["station"].map(cfg.STATION_GROUP)
  
    if merged.duplicated(["station", "datetime"]).any():
        raise ValueError("Duplicated (station, datetime) rows")
   
    return merged.sort_values(["station", "datetime"]).reset_index(drop=True)


   
def missing_report(df): # compute missing counts and percentages per station and variable
    cols=cfg.NUMERIC_COLS+["wd"]
    n_rows=df.groupby("station").size()
   
    na=df.groupby("station")[cols].apply(lambda g: g.isna().sum()).stack().rename("n_missing").reset_index()
    na.columns=["station", "variable", "n_missing"]
    na.insert(1, "group", na["station"].map(cfg.STATION_GROUP))
    na.insert(3, "n_rows", na["station"].map(n_rows).astype(int))
    na["pct_missing"]=100.0*na["n_missing"]/na["n_rows"]
   
    return na 

def flag_nonphysical(df): # set negative pollutant, rain, or wind values to NaN and return (df, count)
    out= df.copy()
    cols= cfg.POLLUTANTS+["RAIN", "WSPM"]
    bad = out[cols] < 0
    out[cols] =out[cols].mask(bad)
    return out, int(bad.sum().sum())

def interp_meteo(df, limit=cfg.METEO_INTERP_H): # linearly fill interior meteo gaps <=limit h per station
    out=df.copy()
    before=int(out[cfg.METEO].isna().sum().sum())
    parts=[]
  
    for _, sub in out.groupby("station", sort=False):
        s=sub.set_index("datetime")
        s[cfg.METEO]=s[cfg.METEO].interpolate(method="time", limit=limit, limit_area="inside")
        parts.append(s.reset_index())
   
    out=pd.concat(parts, ignore_index=True)
    return out, before-int(out[cfg.METEO].isna().sum().sum())




def daily_means(df, min_h=cfg.MIN_HOURS): # daily station means with >=min_h hours; RAIN scaled to daily total
    grp=df.assign(date=df["datetime"].dt.floor("D")).groupby(["station", "date"])[cfg.NUMERIC_COLS]
    means=grp.mean().where(grp.count()>=min_h)
   
    means["RAIN"]=means["RAIN"]*24.0
    means=means.reset_index()
    means.insert(1, "group", means["station"].map(cfg.STATION_GROUP))
    return means




def summary_stats(df): # descriptive hourly statistics by group, individual station, and full dataset
    def stats_rows(sub, name, level): # build summary dict rows for every numeric column in subset
        rows=[]
        for col in cfg.NUMERIC_COLS:
            x=sub[col].dropna().to_numpy()
            rows.append({"level": level, "name": name, "variable": col, "unit": cfg.UNITS[col], "n": x.size, "mean": np.mean(x), "std": np.std(x, ddof=1), "median": np.median(x), "p05": np.percentile(x, 5), "p95": np.percentile(x, 95), "min": np.min(x), "max": np.max(x)})
        return rows
    rows=[]
    for g in cfg.GROUPS:
        rows+=stats_rows(df[df["group"]==g], g, "group")
    for st, sub in df.groupby("station"):
        rows+=stats_rows(sub, st, "station")
    return pd.DataFrame(rows+stats_rows(df, "all", "all"))




def dataset_overview(raw, n_files, n_flagged, n_interp): # summarize dataset size, NA rates, and cleaning counts
    sizes=raw.groupby("station").size()
    items={
        "n_files": n_files, "n_stations": raw["station"].nunique(), "n_rows_total": len(raw),
        "n_rows_per_station_min": int(sizes.min()), "n_rows_per_station_max": int(sizes.max()),
        "start": raw["datetime"].min().isoformat(), "end": raw["datetime"].max().isoformat(),
        "n_rows_with_any_na": int(raw[cfg.NUMERIC_COLS+["wd"]].isna().any(axis=1).sum()),
        "pct_numeric_cells_na": 100.0*raw[cfg.NUMERIC_COLS].isna().sum().sum()/raw[cfg.NUMERIC_COLS].size,
        "n_nonphysical_flagged": n_flagged, "n_meteo_values_interpolated": n_interp,
    }
    return pd.DataFrame({"quantity": list(items), "value": list(items.values())})

def main(argv=None): # CLI entry point: clean raw CSVs and write daily station means and QC tables
    p=argparse.ArgumentParser(description="Clean raw PRSA station CSVs and compute daily means.")
    p.add_argument("--data-dir", type=Path, default=cfg.DATA_DIR)
    p.add_argument("--results-dir", type=Path, default=cfg.RESULTS_DIR)
   
    args=p.parse_args(argv)
    inter, tabs=args.results_dir/"intermediate", args.results_dir/"tables"
    inter.mkdir(parents=True, exist_ok=True)
    tabs.mkdir(parents=True, exist_ok=True)
    
    files=find_csvs(args.data_dir)
    raw=load_all(args.data_dir)
   
    print(f"[clean] loaded {len(files)} files: {len(raw):,} rows, {raw['station'].nunique()} stations")
    
    missing_report(raw).to_csv(tabs/"missing_values.csv", index=False)
    clean, n_flagged=flag_nonphysical(raw)
    clean, n_interp=interp_meteo(clean)
   
    print(f"[clean] flagged {n_flagged} non-physical, interpolated {n_interp} meteo values")
    daily_means(clean).to_csv(inter/"daily_station_means.csv", index=False)
    summary_stats(clean).to_csv(tabs/"summary_statistics.csv", index=False)
    dataset_overview(raw, len(files), n_flagged, n_interp).to_csv(tabs/"dataset_overview.csv", index=False)
    print("[clean] done")

if __name__=="__main__":
    main()