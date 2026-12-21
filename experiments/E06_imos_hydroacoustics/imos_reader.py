"""Python port of the Curtin CMST sea-noise-logger reader (NL_load_logger_data_new.m / load_loggerdatanew.m)
plus drift correction and calibration.

File layout (verified on the 2014 files): 5 ASCII header lines terminated by LF ('Record Header', 'Schedule',
'Sample Rate NNNNN Duration NNN', 'Filter 0 C0=.. C1=.. LF=.. HF=.. PG=.. G=..', 'Filter 1 ...'), then big-endian
uint16 samples (0..65535 over 0..5 V), then an ASCII footer starting '\nRecord Marker\n' with
'First Data-YYYY/MM/DD HH:MM:SS - ticks' (ticks = 1/65536 s, always added) and 'Finalised-...'.
Unlike the MATLAB reader (which reads ceil(Duration*fs) samples), we read every sample between header and footer
(recordings are ~307 s, not 300 s)."""
import numpy as np, datetime as dt, os, re
from scipy import signal

UTC = dt.timezone.utc
def _t(s): return dt.datetime.strptime(s, "%d-%b-%Y %H:%M:%S").replace(tzinfo=UTC).timestamp()

# From MH370/3315_3250_3376__MetaData.txt (Curtin). offset = instrument clock - UTC at the two GPS clock checks.
DEPLOY = {
    "3376": dict(name="Perth Canyon E24", lat=-(31 + 50.530/60), lon=115 + 0.824/60, depth_m=390,
                 sens_dB=-196.0, cal="529482AC.DAT", clk=[(_t("26-Nov-2013 10:49:15"), -0.021), (_t("03-Dec-2014 08:58:04"), -5.435)]),
    "3315": dict(name="Perth Canyon E09 (RCS)", lat=-(31 + 52.033/60), lon=115 + 0.068/60, depth_m=436,
                 sens_dB=-197.8, cal="52946955.DAT", clk=[(_t("26-Nov-2013 10:49:15"), -0.021), (_t("31-Mar-2014 09:43:49"), 31.761)]),
    "3250": dict(name="Kimberley/Scott Reef E17", lat=-(15 + 29.002/60), lon=121 + 15.060/60, depth_m=216,
                 sens_dB=-197.7, cal="5236BCF7.DAT", clk=[(_t("16-Sep-2013 07:24:42"), 0.001), (_t("02-Sep-2014 06:42:32"), 30.686)]),
}

def read_dat(path):
    b = open(path, "rb").read()
    pos = 0; hdr = []
    for _ in range(5):
        e = b.index(b"\n", pos); hdr.append(b[pos:e].decode("latin1").rstrip("\r")); pos = e + 1
    f0 = b.rfind(b"\nRecord Marker")
    if f0 < 0: raise ValueError("no footer in " + path)
    nbytes = (f0 - pos) // 2 * 2
    counts = np.frombuffer(b[pos:pos + nbytes], dtype=">u2").astype(np.float64)
    footer = b[f0 + 1:].decode("latin1").split("\n")
    m = re.search(r"Sample Rate\s+(\d+)\s+Duration\s+(\d+)", hdr[2]); fs_tot = float(m.group(1))
    def chan(line):
        g = dict(re.findall(r"(C\d|LF|HF|PG|G)=(\d+)", line)); return g
    f0d, f1d = chan(hdr[3]), chan(hdr[4])
    nch = int(f0d["C0"]) + int(f0d["C1"]) + int(f1d["C2"]) + int(f1d["C3"])
    fs = fs_tot / nch
    assert nch == 1, "multi-channel not needed here"
    overload = bool(counts.max() > 6e4 or counts.min() < 5.5e3)
    volts = counts * 5.0 / 65536.0; volts -= volts.mean()
    fd = [l for l in footer if l.startswith("First Data")][0]
    mm = re.match(r"First Data-(\d{4}/\d\d/\d\d \d\d:\d\d:\d\d)\s*-\s*(\d+)", fd)
    clock = dt.datetime.strptime(mm.group(1), "%Y/%m/%d %H:%M:%S").replace(tzinfo=UTC).timestamp() + int(mm.group(2)) / 65536.0
    return dict(header=hdr, footer=footer, volts=volts, fs=fs, clock_start=clock, overload=overload,
                filter0=f0d, nsamp=len(volts))

def utc_from_clock(sid, clock):
    (t1, o1), (t2, o2) = DEPLOY[sid]["clk"]
    off = o1 + (o2 - o1) * (clock - t1) / (t2 - t1)
    return clock - off

_gain_cache = {}
def system_gain(sid, caldir):
    """System gain |H(f)|^2 in dB (re V^2 per V^2 input): Welch PSD of the white-noise calibration file minus -90 dB re V^2/Hz."""
    if sid in _gain_cache: return _gain_cache[sid]
    r = read_dat(os.path.join(caldir, DEPLOY[sid]["cal"]))
    f, p = signal.welch(r["volts"], fs=r["fs"], nperseg=8192, noverlap=4096, window="hann")
    g = 10 * np.log10(p) + 90.0
    _gain_cache[sid] = (f, g, r)
    return _gain_cache[sid]

def to_pressure(volts, fs, sid, caldir, fmin=5.0):
    """Calibrated pressure (uPa) via FFT-domain division by sqrt(gain) and hydrophone sensitivity. Below fmin set to 0."""
    f, g, _ = system_gain(sid, caldir)
    n = len(volts); F = np.fft.rfft(volts); ff = np.fft.rfftfreq(n, 1 / fs)
    gl = np.interp(ff, f, g)
    H = 10 ** (-(gl + DEPLOY[sid]["sens_dB"]) / 20.0)
    H[ff < fmin] = 0.0
    return np.fft.irfft(F * H, n)
