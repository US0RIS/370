"""Decode NCEP GDAS BUFR dump files (original GTS reports of 7-8 Mar 2014, from s3://noaa-reanalyses-pds
observations/reanalysis/conv/convbufr/{sfcshp,aircft,aircar,adpsfc}) with NCEPLIBS-bufr `debufr`
(built from github.com/NOAA-EMC/NCEPLIBS-bufr @ a48a6fb, embedded DX tables) and flatten each subset to one row.
Usage: python3 -I decode.py <debufr_binary> <bufr_d file> <out.csv>"""
import sys, subprocess, re, csv, os, tempfile
KEYS = ["YEAR", "MNTH", "DAYS", "HOUR", "MINU", "SECO", "RPID", "ACRN", "ACID", "CLAT", "CLON", "CLATH", "CLONH",
        "FLVL", "PRLC", "HEIT", "PSAL", "IALT", "PRWE", "PSW1", "HOVI", "TOST", "BUHD", "BORG", "WDIR", "WSPD", "TMDB",
        "SST1", "TOSD", "PRES", "PMSL"]
def main(debufr, f, out):
    tmp = tempfile.NamedTemporaryFile(suffix=".txt", delete=False).name
    subprocess.run([debufr, "-o", tmp, f], check=True, stdout=subprocess.DEVNULL)
    rows, cur, mtype = [], None, None
    pat = re.compile(r"^\d{6}\s+(\S+)\s+(.*?)\s{2,}")
    for line in open(tmp, errors="replace"):
        if line.startswith("MESSAGE TYPE"):
            if cur: rows.append(cur)
            mtype = line.split()[2]; cur = {"mtype": mtype}; continue
        if cur is None: continue
        m = pat.match(line)
        if m and m.group(1) in KEYS and m.group(1) not in cur:
            v = m.group(2).strip()
            cur[m.group(1)] = v.split()[0] if v and m.group(1) not in ("RPID", "ACID", "ACRN") else v
    if cur: rows.append(cur)
    os.unlink(tmp)
    with open(out, "w", newline="") as fo:
        w = csv.DictWriter(fo, ["mtype"] + KEYS); w.writeheader(); w.writerows(rows)
    print(f, len(rows), "subsets")
if __name__ == "__main__": main(*sys.argv[1:4])
