import numpy as np
import pandas as pd
import config as cfg

UGM3_PER_PPB={"O3": 48.0/24.45, "NO2": 46.01/24.45} # ug/m3 per ppb at 25 C, 1013.25 hPa

def add_ox(daily): # add total oxidant Ox=O3+NO2 in ppb to separate NO titration from O3 production
    out=daily.copy()
    out["OX_ppb"]=out["O3"]/UGM3_PER_PPB["O3"]+out["NO2"]/UGM3_PER_PPB["NO2"]
    return out