"""Re-rank all 209 catalog mechanisms by E17 criteria:
 (i)  original 7-8 Mar 2014 observations obtainable NOW from this environment (checked in E17/E11/E06/access_log; not assumed),
 (ii) a detection would give an independent position / timing / exclusion constraint (catalog info_value_score),
 (iii) not already comprehensively investigated here (status + experiment coverage).
Low plausibility is NOT used to drop an entry; it enters only as a multiplicative factor with a floor of 0.02 so that
independently verifiable low-probability channels stay visible. Output: rerank.csv (all), printed top 25."""
import yaml, os, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
H = yaml.safe_load(open(f"{ROOT}/catalog/hypotheses.yaml"))["hypotheses"]
# obtainable-now verdicts verified in this repo (1 = raw 2014 data in hand or downloadable here; 0.5 = partial/proxy; 0 = blocked/agency/none)
OBT = {"H001": 0, "H005": 0, "H006": 0, "H011": 0, "H209": 0, "H010": 0, "H186": 0,        # LAADS / geostationary archives blocked
       "H002": 0, "H036": 0, "H053": 0, "H063": 0, "H047": 0.5, "H192": 0.5,                # OLS (NOAA order pending), SAR, ADS-B sats, Inmarsat
       "H079": 0, "H080": 0, "H083": 0, "H101": 0, "H096": 0, "H086": 0, "H070": 0,         # IMS (EarthScope 204), OHASISBIO
       "H081": 1, "H082": 1, "H097": 1, "H095": 1, "H105": 1, "H098": 1,                     # IMOS PC/KIM/Portland
       "H084": 1, "H100": 1, "H069": 1, "H087": 1,                                            # open seismometers (EarthScope)
       "H164": 1, "H185": 1, "H018": 0.5, "H183": 1, "H184": 0.5,                            # GDAS dumps (ships, AMDAR), radiosondes
       "H027": 0, "H028": 0, "H032": 0, "H033": 0, "H060": 0, "H207": 0, "H065": 0,          # radars, WSPR, lightning
       "H088": 0, "H092": 0, "H168": 0, "H169": 0, "H199": 0, "H153": 0, "H152": 0,
       "H118": 0, "H119": 0, "H132": 0, "H136": 0, "H137": 0, "H120": 1, "H194": 0,
       "H045": 1, "H046": 1, "H039": 1, "H040": 1, "H041": 1, "H042": 1, "H043": 1, "H044": 1,
       "H138": 1, "H139": 0.5, "H150": 1, "H151": 1, "H165": 0, "H108": 1, "H117": 0.5, "H141": 0.5, "H208": 0.5,
       "H203": 0, "H179": 0, "H180": 0, "H177": 0, "H178": 0, "H109": 0, "H130": 0, "H131": 0.5, "H175": 0}
# coverage in this repo: 1 = comprehensively investigated (E01-E17), 0.5 = partly, 0 = not
COV = {"H039": 1, "H040": 1, "H041": 1, "H042": .5, "H043": 1, "H044": 1, "H076": 1, "H077": 1, "H081": 1, "H082": 1, "H097": 1,
       "H105": 1, "H095": .5, "H084": 1, "H164": 1, "H185": .5, "H018": .5, "H047": .5, "H192": .5, "H108": 1, "H117": .5, "H005": .5,
       "H209": .5, "H001": .5, "H037": 1, "H038": 1, "H007": 1, "H188": 1, "H009": 1, "H008": 1, "H120": .5, "H100": 0, "H069": 0.5,
       "H045": 0, "H046": 0, "H183": 0, "H098": .5, "H138": .5, "H139": .5, "H151": .5, "H150": 0}
rows = []
for h in H:
    i = h["id"]; st = h["status"]
    obt = OBT.get(i, 0.0 if "BLOCKED" in str(h.get("archive_access", "")).upper() else (0.5 if "REACHABLE" in str(h.get("archive_access", "")).upper() else 0.0))
    cov = COV.get(i, 1.0 if st == "ruled_out_quantitatively" else (0.7 if st == "previously_studied" else 0.0))
    plaus = max(float(h.get("plausibility_score") or 0), 0.02)
    if st == "ruled_out_quantitatively": plaus = min(plaus, 0.02)
    info = float(h.get("info_value_score") or 0)
    score = obt*info*plaus*(1 - cov)
    rows.append(dict(id=i, name=h["name"][:80], status=st, obtainable_now=obt, info_value=info, plausibility=plaus,
                     investigated=cov, e17_score=round(score, 5), supporting=bool(h.get("supporting_dataset", False))))
d = pd.DataFrame(rows).sort_values(["e17_score", "info_value"], ascending=False)
d.to_csv(f"{os.path.dirname(__file__)}/rerank.csv", index=False)
print(d.head(25).to_string(index=False))
print("\nhigh info (>=0.8), plausibility >= 0.1, NOT obtainable now (blocked list):")
print(d[(d.info_value >= .8) & (d.obtainable_now == 0) & (d.plausibility >= .1) & (d.status != "ruled_out_quantitatively")][["id", "name", "status", "plausibility", "info_value"]].to_string(index=False))
