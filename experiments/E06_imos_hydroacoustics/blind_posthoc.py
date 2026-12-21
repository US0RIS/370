"""POST-HOC (not pre-registered) sensitivity run: the frozen 'harmonic' veto (peaky > 0.55) rejected the 05:18 positive
control and the reproduced Curtin 01:33 arrivals. Re-run blind.py with the veto relaxed to peaky > 0.75."""
import sys, json, classify2 as C, blind as B
orig = C.classify2
def relaxed(d):
    d = orig(d); m = (d.cls2 == "harmonic") & (d.peaky <= 0.75); d.loc[m, "cls2"] = "candidate"; d["cand"] = d.cls2 == "candidate"; return d
B.classify2 = relaxed
import builtins
B.HERE_OUT = B.HERE
_dump = json.dump
def dump(obj, f, **k): return _dump(obj, open(f"{B.HERE}/blind_posthoc_peaky075.json", "w"), **k)
B.json.dump = dump
B.run("unblind")
