"""Atomic checkpoints (ADR-8): pickle -> temp file in the same directory -> fsync -> os.replace (atomic on POSIX and
Windows). The checkpoint holds the pipeline position, the active solver's full state (particles, weights, kernel
adaptation, RNG bit-generator state) and the results accumulated so far, so a resumed run continues bit-identically."""
from __future__ import annotations
import glob, hashlib, os, pickle, tempfile


def write_atomic(path: str, obj) -> tuple[int, str]:
    d = os.path.dirname(os.path.abspath(path)); os.makedirs(d, exist_ok=True)
    data = pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL)
    fd, tmp = tempfile.mkstemp(dir=d, prefix='.tmp_ckpt_')
    try:
        with os.fdopen(fd, 'wb') as f:
            f.write(data); f.flush(); os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp): os.unlink(tmp)
        raise
    return len(data), hashlib.sha256(data).hexdigest()


def read(path: str):
    with open(path, 'rb') as f:
        return pickle.load(f)


def prune(directory: str, keep: int = 3):
    files = sorted(glob.glob(os.path.join(directory, 'ckpt_*.pkl')), key=os.path.getmtime)
    for f in files[:-keep]:
        try: os.unlink(f)
        except OSError: pass
