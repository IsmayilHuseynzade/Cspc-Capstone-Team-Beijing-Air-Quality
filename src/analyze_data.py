import numpy as np
import pandas as pd
import config as cfg

UGM3_PER_PPB={"O3": 48.0/24.45, "NO2": 46.01/24.45} # ug/m3 per ppb at 25 C, 1013.25 hPa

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
