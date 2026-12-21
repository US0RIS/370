"""E20 task 1: inventory of non-IMOS hydroacoustic archives for 8 Mar 2014 00:00-03:00 UTC.
SEANOE (www.seanoe.org): JSON API /api/full-search-response (query) and /api/find-by-id/<docId> (file list, licence).
AAD (data.aad.gov.au): metadata JSON /metadata/api/records/<entry_id>?format=json; EDS dataset /eds/api/dataset/<eds_id>;
object listing /eds/api/dataset/<uuid>/objects?recursive=true (names, sizes; no download). The EDS download needs an e-mail
address to be submitted (POST /eds/api/dataset/<uuid>/download, returns a pre-signed link and e-mails it); NOT done here.
Writes aad_listing_20140307_08.csv (file names/sizes for 7-8 Mar 2014) and inventory_meta.json."""
import json, os, subprocess, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.abspath(HERE + "/../../data/cache/e20"); os.makedirs(OUT, exist_ok=True)
def get(url, fn):
    p = f"{OUT}/{fn}"
    if not os.path.exists(p): subprocess.run(["curl", "-s", "--max-time", "600", "-o", p, url], check=True)
    return json.load(open(p))
meta = {}
for doc in ("46124", "51007", "101039"):
    d = get(f"https://www.seanoe.org/api/find-by-id/{doc}", f"seanoe_{doc}.json")
    meta[f"seanoe_{doc}"] = dict(title=d["title"], doi=d["publicationDoi"], licence=d["licenceUrl"], files=[(f["fileName"], f["size"], f["openAccess"]) for f in d["files"]])
rec = get("https://data.aad.gov.au/metadata/api/records/AAS_4102_longTermAcousticRecordings?format=json", "aad_AAS_4102_ltar.json")["data"]
meta["aad_record"] = dict(title=rec["entry_title"], doi=rec["data_set_citation"]["dataset_doi"], licence="CC-BY 4.0 (use_constraints)", sample_rate="12 kHz nominal, 16-bit WAV (abstract)",
                          downloads=[(u["description"], u["url"]) for u in rec["related_url"] if "2014" in u["description"]])
rows = []
for eds, site in (("4502", "Kerguelen2014"), ("4501", "Casey2014")):
    ds = get(f"https://data.aad.gov.au/eds/api/dataset/{eds}", f"aad_eds_{eds}.json")
    objs = get(f"https://data.aad.gov.au/eds/api/dataset/{ds['uuid']}/objects?recursive=true&removeBasePath=true", f"aad_objs_{eds}.json")
    wav = sorted(o["name"] for o in objs if o.get("name", "").endswith(".wav"))
    meta[site] = dict(eds_id=eds, uuid=ds["uuid"], bytes=ds["counts"]["byte_count"], objects=ds["counts"]["object_count"], n_wav=len(wav), first=wav[0], last=wav[-1],
                      visibility=ds["dataset_visibility_status"])
    for o in objs:
        n = o.get("name", "")
        if ("2014-03-07" in n or "2014-03-08" in n): rows.append(dict(site=site, name=n, size=o["size"]))
lib = get("https://data.aad.gov.au/eds/api/dataset/5091", "aad_eds_5091.json")
lobjs = get(f"https://data.aad.gov.au/eds/api/dataset/{lib['uuid']}/objects?recursive=true&removeBasePath=true", "aad_objs_5091.json")
meta["BlueFinLibrary_8Mar2014_files"] = sorted(o["name"] for o in lobjs if ("2014-03-08" in o.get("name", "") or "20140308" in o.get("name", "")))
pd.DataFrame(rows).to_csv(f"{HERE}/aad_listing_20140307_08.csv", index=False)
json.dump(meta, open(f"{HERE}/inventory_meta.json", "w"), indent=1)
for k, v in meta.items(): print(k, json.dumps(v)[:600])
