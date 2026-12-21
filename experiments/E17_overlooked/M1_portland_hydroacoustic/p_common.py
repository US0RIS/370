"""Portland (3274) registration for the E06 reader/feature/detector chain (code reused unchanged from E06).
Clock: no GPS clock-check values are published in the bucket for 3274, so UTC = instrument clock (zero drift assumed).
Drift of the three E06 Curtin loggers was 0.015-0.25 s/day; 97 days after deployment this gives |error| <= ~25 s,
carried as a +-30 s timing uncertainty in every window below."""
import os, sys, datetime as dt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/../../..")
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import imos_reader as R
UTC = dt.timezone.utc
def _t(s): return dt.datetime.strptime(s, "%Y-%m-%d %H:%M:%S").replace(tzinfo=UTC).timestamp()
R.DEPLOY["3274"] = dict(name="Portland E41", lat=-38.53696667, lon=141.24756667, depth_m=159, sens_dB=-196.0,
                        cal="54E49F6D.DAT", clk=[(_t("2013-12-01 12:00:00"), 0.0), (_t("2014-11-27 02:15:00"), 0.0)])
STA = (-38.53696667, 141.24756667)
CACHE = f"{ROOT}/data/cache/imos"; CALDIR = f"{CACHE}/cal3274"; RAW = f"{CACHE}/raw/3274"; FEAT = f"{CACHE}/features/3274"
CLOCK_UNC_S = 30.0
