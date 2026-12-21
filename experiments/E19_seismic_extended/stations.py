"""E19 station list (fixed from geometry only, before any waveform was fetched; see FREEZE.md).

tier A: island or coastal (<= 50 km from the coast, or an island too small for Natural Earth 50 m) station within
        3,000 km of the 7th arc (20-42 S) with an open-water great circle (land fraction < 2 % excluding the last
        150 km) from >= 50 % of the arc points.  These form the PRIMARY stack.
tier B: requested by the task/BACKLOG B13, or used in E04b, but outside the tier-A rule (range > 3,000 km, inland,
        or Antarctic).  Analysed individually and in a secondary stack (exploratory).
Channel: lowest sample rate >= 20 sps on the vertical (S1 BHZ is 10 sps, so S1 uses HHZ)."""
# key: (net, sta, loc, cha, tier, note)
STATIONS = [
    # --- tier A: islands ---
    ("II", "COCO", "10", "BHZ", "A", "Cocos (Keeling) I.; used in E04/E04b"),
    ("AU", "XMIS", "", "BHZ", "A", "Christmas I.; used in E04b"),
    ("G", "AIS", "00", "BHZ", "A", "Amsterdam I.; used in E04/E04b"),
    ("G", "PAF", "00", "BHZ", "A", "Kerguelen (Port-aux-Francais); NEW"),
    ("G", "CRZF", "10", "BHZ", "A", "Crozet (Ile de la Possession); NEW; loc 00 returns HTTP 204 for Mar 2014, loc 10 served"),
    ("G", "RODM", "00", "BHZ", "A", "Rodrigues; used in E04b"),
    ("G", "ROCAM", "00", "BHZ", "A", "Rodrigues (second site); NEW"),
    ("GE", "GSI", "", "BHZ", "A", "Gunungsitoli, Nias I.; NEW"),
    # --- tier A: Western Australia coast ---
    ("AU", "GIRL", "", "BHZ", "A", "Giralia WA; used in E04b"),
    ("S1", "AUCAR", "", "HHZ", "A", "Carnarvon WA; NEW"),
    ("AU", "MTKN", "00", "SHZ", "A", "Mt Kenneth (Perth) WA; NEW"),
    ("AU", "CARL", "00", "SHZ", "A", "Carlisle (Perth) WA; NEW"),
    ("S1", "AUMAZ", "", "HHZ", "A", "Perth hills WA; NEW"),
    ("AU", "MUN", "", "BHZ", "A", "Mundaring WA; NEW"),
    ("S1", "AUBUS", "", "HHZ", "A", "Busselton WA; used in E04b (BHZ 10 sps there)"),
    ("AU", "RKGY", "", "SHZ", "A", "Rocky Gully WA; NEW"),
    ("S1", "AUALB", "", "HHZ", "A", "Albany WA; used in E04b (BHZ 10 sps there)"),
    # --- tier A: Java / Sumatra / Lesser Sunda / Sulawesi coast (south-facing) ---
    ("GE", "CISI", "", "BHZ", "A", "Cisompet, W Java; NEW"),
    ("GE", "UGM", "", "BHZ", "A", "Wanagama, Yogyakarta; NEW"),
    ("GE", "SMRI", "", "BHZ", "A", "Semarang, C Java; NEW"),
    ("GE", "JAGI", "", "BHZ", "A", "Jajag, E Java; NEW"),
    ("GE", "MNAI", "", "BHZ", "A", "Manna, SW Sumatra; NEW"),
    ("PS", "KSI", "00", "BHZ", "A", "Kotabumi, S Sumatra; NEW"),
    ("GE", "MMRI", "", "BHZ", "A", "Maumere, Flores; NEW"),
    ("II", "KAPI", "00", "BHZ", "A", "Kappang, Sulawesi; NEW"),
    ("GE", "SOEI", "", "BHZ", "A", "Soe, Timor; NEW"),
    ("GE", "LHMI", "", "BHZ", "A", "Lhokseumawe, N Sumatra; NEW"),
    # --- tier B ---
    ("II", "DGAR", "00", "BHZ", "B", "Diego Garcia, 3,671 km; E04 used 2 h of a mirror copy"),
    ("G", "RER", "00", "BHZ", "B", "Reunion, 3,273 km; used in E04b"),
    ("MR", "MRIV", "", "HHZ", "B", "Mauritius, 3,229 km; NEW"),
    ("AU", "MAW", "", "BHZ", "B", "Mawson, Antarctica, 3,165 km; NEW (requested)"),
    ("IU", "CASY", "00", "BHZ", "B", "Casey, Antarctica, 3,336 km; NEW"),
    ("G", "DRV", "00", "BHZ", "B", "Dumont d'Urville, Antarctica, 4,504 km; NEW (requested)"),
    ("II", "PALK", "10", "BHZ", "B", "Pallekele, Sri Lanka, 3,995 km, 97 km inland; NEW (requested); loc 00 has no 8 Mar data (HTTP 204), loc 10 served"),
    ("II", "MSEY", "00", "BHZ", "B", "Mahe, Seychelles, 4,798 km; NEW (requested)"),
    ("GE", "KAAM", "", "BHZ", "B", "Kaafu atoll, Maldives, 4,117 km; NEW (requested)"),
    ("GE", "HMDM", "", "BHZ", "B", "Hanimaadhoo, Maldives, 4,537 km; NEW (requested)"),
    ("IN", "MNC", "", "HHZ", "B", "Minicoy, Lakshadweep, 4,659 km; NEW (requested)"),
    ("IU", "NWAO", "00", "BHZ", "B", "Narrogin WA, 147 km inland; NEW"),
]
def sid(s): return f"{s[0]}.{s[1]}.{s[2]}.{s[3]}"
