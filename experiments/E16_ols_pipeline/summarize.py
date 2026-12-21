"""Fill the TEST table and provenance hashes in README.md from tests_out/ (all TEST, never results)."""
import glob
import hashlib
import json
import os
import re

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
os.chdir(ROOT)
D = "experiments/E16_ols_pipeline"
R = json.load(open(f"{D}/tests_out/TEST_results.json"))


def f(x, n=2):
    return "—" if x is None else (f"{x:.{n}f}" if isinstance(x, (int, float)) else str(x))


L = []
t1 = R.get("T1_geometry", {})
L.append("**T1 scan geometry vs EOG `samples` layer (residual in smooth samples, 5/50/95 %):** " + "; ".join(
    f"{k.split('/')[1]}: {', '.join(f(v, 1) for v in d['sample_residual_pct_5_50_95'])} (n = {d['n']})" for k, d in t1.items()))
t2 = R.get("T2_roundtrip", {})
L.append(f"\n**T2 native OIS writer → decoder round trip:** {t2.get('frac_abs_dT_le_0p5K', 0) * 100:.3f} % of {t2.get('n')} pixels "
         f"re-geolocate to the source grid within 0.5 K; endian {t2.get('endian')}; synthetic files are auto-labelled TEST.")
L.append("\n**T3 full S1 chain on stand-ins** (E02 ensemble moved rigidly under the test pass; z* = 99.5 % quantile of G under "
         "1000 translations; P(detect) = fraction of injected contrails at translated posterior segments with −z ≥ z*):\n")
L.append("| stand-in | sensitive / observed fraction | bin MAD (K) | z* | G (p) | posterior-mean d (τ 0.3, 0.1 km) |")
L.append("|---|---|---|---|---|---|")
t3 = R.get("T3_s1_standins", {})
for k, d in t3.items():
    L.append(f"| {k} | {f(d['frac_valid'])} / {f(d['frac_observed'])} | {', '.join(f(x) for x in d['bin_mad_K'])} | "
             f"{f(d['z_star'], 1)} | {f(d['G'], 1)} ({f(d['p'], 3)}) | {f(d['posterior_mean_d_tau0.3_w0.1'], 3)} |")
L.append("\nInjection–recovery P(detect at z*) by width (km) × τ:\n")
taus = ["0.1", "0.2", "0.3", "0.5", "1.0"]
L.append("| stand-in | width | " + " | ".join(f"τ={t}" for t in taus) + " | line ΔT at τ=1 (K) |")
L.append("|---|---|" + "---|" * (len(taus) + 1))
for k, d in t3.items():
    for w, dd in d["injection"].items():
        L.append(f"| {k} | {w} | " + " | ".join(f(dd[t]["p_detect"]) for t in taus) + f" | {f(dd['1.0']['line_dT_median_K'])} |")
L.append("\n**T4 generic injection (random 15 km segments; per-segment z vs the random null, no look-elsewhere):** "
         "P(z ≤ −5) [P(z ≤ −20)]; null false-alarm rates in the last column.\n")
L.append("| background | w0.1 τ0.3 | w0.1 τ1 | w0.3 τ0.3 | w0.3 τ1 | w1 τ0.3 | w1 τ1 | null P(z≤−5) [P(z≤−20)] |")
L.append("|---|---|---|---|---|---|---|---|")
for k, d in R.get("T4_generic_injection", {}).items():
    c = d["curves"]
    cell = lambda key: f"{f(c[key]['p_z_le_m5'])} [{f(c[key]['p_z_le_m20'])}]" if key in c else "—"
    L.append(f"| {k} | " + " | ".join(cell(x) for x in ("w0.1_tau0.3", "w0.1_tau1.0", "w0.3_tau0.3", "w0.3_tau1.0", "w1.0_tau0.3", "w1.0_tau1.0"))
             + f" | {f(d['null_fp_rates']['z<=-5'], 4)} [{f(d['null_fp_rates']['z<=-20'], 4)}] |")
t5 = R.get("T5_point_injection", {})
if t5:
    L.append(f"\n**T5 visible point-source injection (F15 2014-03-07 corridor window, moon down; background DN median/99 % = "
             f"{', '.join(f(x, 0) for x in t5['vis_dn_pct_50_99'])}):** P(z ≥ 6) = " +
             ", ".join(f"{k.replace('amp', '').replace('DN', ' DN')}: {f(v['p_detect_z6'])}" for k, v in t5["curves"].items()))
t6 = R.get("T6_census", {})
if t6:
    L.append("\n**T6 negative-control census (F15, corridor box 84–104°E 36–6°S, best-covering orbit each night):** "
             "linear cold features (z ≤ −5) / visible points (z ≥ 6) per 10⁴ km²: " +
             "; ".join(f"{k[:8]} {k[8:]}: {f(v['linear_per_1e4km2'])} / {f(v['point_per_1e4km2'])}" for k, v in t6.items()))
cli = glob.glob(f"{D}/tests_out/cli_synth_f16_2014/run_log.json")
if cli:
    rl = json.load(open(cli[0]))
    for s in rl["scenes"]:
        s1 = s.get("S1", {})
        if "G" in s1:
            L.append(f"\n**CLI end-to-end on the synthetic native F16 2014 file** (true 2014 F16 geometry and E02 ensemble, F18 2013 "
                     f"background): G = {f(s1['G'])}, p = {f(s1['p'], 3)}, z* = {f(s1['z_star'], 1)}, sensitive fraction "
                     f"{f(s1['frac_valid'])}, decision `{s1['decision']}`; injection P(detect) w=1 km: " +
                     ", ".join(f"τ{t}: {f(v['p_detect'])}" for t, v in s1['injection']['1.0'].items()) +
                     "; w=0.3 km: " + ", ".join(f"τ{t}: {f(v['p_detect'])}" for t, v in s1['injection']['0.3'].items()) +
                     "; w=0.1 km: all ≤ " + f(max(v['p_detect'] for v in s1['injection']['0.1'].values())) + ".")
test_md = "\n".join(L)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


code = hashlib.sha256()
for p in sorted(glob.glob("mh370ols/**/*.py", recursive=True)):
    code.update(p.encode()); code.update(open(p, "rb").read())
hashes = (f"* `FREEZE.md` sha256: `{sha(D + '/FREEZE.md')}`\n"
          f"* `mh370ols/` code (sorted *.py, path+content) sha256: `{code.hexdigest()}`\n"
          f"* `run_tests.py` sha256: `{sha(D + '/run_tests.py')}`")
s = open(f"{D}/README.md").read()
s = re.sub(r"(## TEST results \(stand-ins; never results\)\n).*?(\n## Assumptions)", lambda m: m.group(1) + test_md + "\n" + m.group(2), s, flags=re.S)
s = re.sub(r"(## Provenance and hashes\n).*", lambda m: m.group(1) + hashes + "\n", s, flags=re.S)
open(f"{D}/README.md", "w").write(s)
print(test_md); print(hashes)
