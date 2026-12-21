"""Resource monitoring (CPU, RAM via psutil; GPU via nvidia-smi when present) and resource limits."""
from __future__ import annotations
import os, shutil, subprocess, threading, time

try:
    import psutil
except ImportError:          # monitoring degrades gracefully
    psutil = None


def gpu_sample():
    exe = shutil.which('nvidia-smi')
    if not exe: return {}
    try:
        out = subprocess.run([exe, '--query-gpu=utilization.gpu,memory.used', '--format=csv,noheader,nounits'],
                             capture_output=True, text=True, timeout=5,
                             # Windows: workers are detached, so a console child would flash a window every sample
                             creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0)).stdout.strip().splitlines()
        if not out: return {}
        u, m = out[0].split(',')
        return {'gpu_util': float(u), 'gpu_mem_mb': float(m)}
    except Exception:
        return {}


def sample(pid=None, gpu=True) -> dict:
    s = {}
    if psutil is not None:
        p = psutil.Process(pid or os.getpid())
        with p.oneshot():
            s['cpu_pct'] = p.cpu_percent(interval=None)
            s['rss_mb'] = p.memory_info().rss / 2 ** 20
        s['sys_mem_pct'] = psutil.virtual_memory().percent
        s['sys_cpu_pct'] = psutil.cpu_percent(interval=None)
    if gpu: s.update(gpu_sample())
    return s


def set_limits(threads=None, nice=None):
    """Call at worker start, before heavy imports: thread caps for BLAS/Numba and process priority."""
    if threads:
        for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
            os.environ[k] = str(int(threads))
        import sys
        if 'numba' in sys.modules:      # already imported (e.g. a foreground run): the env var is too late
            try:
                nb = sys.modules['numba']
                nb.set_num_threads(max(1, min(int(threads), nb.config.NUMBA_NUM_THREADS)))
            except Exception:
                pass
    if nice is not None and psutil is not None:
        try:
            p = psutil.Process()
            if os.name == 'nt': p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS if nice > 0 else psutil.NORMAL_PRIORITY_CLASS)
            else: p.nice(int(nice))
        except Exception:
            pass


class Monitor(threading.Thread):
    """Background sampler. `breach` is set (with a reason) when a configured limit is exceeded."""
    def __init__(self, store, run_id, every_s=5.0, max_rss_mb=None, max_sys_mem_pct=None, gpu=True):
        super().__init__(daemon=True)
        self.store, self.run_id, self.every = store, run_id, every_s
        self.max_rss, self.max_sys, self.gpu = max_rss_mb, max_sys_mem_pct, gpu
        self.breach = None; self._stop = threading.Event(); self.last = {}

    def run(self):
        if psutil is not None: psutil.Process().cpu_percent(interval=None)
        while not self._stop.wait(self.every):
            try:
                s = sample(gpu=self.gpu); self.last = s
                self.store.add_resource(self.run_id, s); self.store.add_event(self.run_id, 'resource', s)
                if self.max_rss and s.get('rss_mb', 0) > self.max_rss:
                    self.breach = f"rss {s['rss_mb']:.0f} MB > limit {self.max_rss} MB"
                if self.max_sys and s.get('sys_mem_pct', 0) > self.max_sys:
                    self.breach = f"system memory {s['sys_mem_pct']:.0f}% > limit {self.max_sys}%"
            except Exception as e:  # never kill the run because monitoring failed
                self.last = {'error': str(e)}

    def stop(self):
        self._stop.set()
