"""SQLite store (ADR-8). One database per workspace, WAL mode, safe for concurrent writers (one connection per
call/thread, busy timeout). See docs/engine/RUNTIME_API.md for the table and method reference."""
from __future__ import annotations
import io, json, os, sqlite3, time, uuid, zlib, hashlib, socket
from contextlib import contextmanager
import numpy as np

SCHEMA = """
CREATE TABLE IF NOT EXISTS experiments(id TEXT PRIMARY KEY, name TEXT, preset TEXT, config_yaml TEXT, config_hash TEXT, created_at REAL);
CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY, experiment_id TEXT, replica INTEGER, seed INTEGER, label TEXT, status TEXT,
  pid INTEGER, host TEXT, created_at REAL, started_at REAL, updated_at REAL, finished_at REAL, progress REAL, stage INTEGER,
  n_stages INTEGER, message TEXT, result_json TEXT, checkpoint_path TEXT, config_json TEXT);
CREATE INDEX IF NOT EXISTS runs_exp ON runs(experiment_id);
CREATE TABLE IF NOT EXISTS stages(run_id TEXT, stage INTEGER, t_obs REAL, label TEXT, n_temper INTEGER, ess REAL, log_z_inc REAL,
  log_z REAL, n_alive INTEGER, acc_rate REAL, n_families INTEGER, wall_s REAL, created_at REAL, PRIMARY KEY(run_id, stage));
CREATE TABLE IF NOT EXISTS particles(run_id TEXT, stage INTEGER, t REAL, blob BLOB, created_at REAL, PRIMARY KEY(run_id, stage));
CREATE TABLE IF NOT EXISTS trajectories(id INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT, kind TEXT, family TEXT, weight REAL,
  loglik REAL, log_prior REAL, n_legs INTEGER, params_json TEXT, summary_json TEXT, history BLOB, preserved INTEGER DEFAULT 0, created_at REAL);
CREATE INDEX IF NOT EXISTS traj_run ON trajectories(run_id, kind);
CREATE TABLE IF NOT EXISTS families(run_id TEXT, family TEXT, key_json TEXT, first_stage INTEGER, last_stage INTEGER, status TEXT,
  killed_by TEXT, mass REAL, log_evidence REAL, n_particles INTEGER, updated_at REAL, PRIMARY KEY(run_id, family));
CREATE TABLE IF NOT EXISTS events(id INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT, ts REAL, type TEXT, level TEXT, payload_json TEXT);
CREATE INDEX IF NOT EXISTS events_run ON events(run_id, id);
CREATE TABLE IF NOT EXISTS checkpoints(run_id TEXT, stage INTEGER, path TEXT, bytes INTEGER, sha256 TEXT, created_at REAL);
CREATE TABLE IF NOT EXISTS control(run_id TEXT PRIMARY KEY, command TEXT, issued_at REAL);
CREATE TABLE IF NOT EXISTS resources(run_id TEXT, ts REAL, cpu_pct REAL, rss_mb REAL, sys_mem_pct REAL, gpu_util REAL, gpu_mem_mb REAL);
CREATE TABLE IF NOT EXISTS layers(run_id TEXT, name TEXT, geojson TEXT, meta_json TEXT, created_at REAL, PRIMARY KEY(run_id, name));
CREATE TABLE IF NOT EXISTS analyses(id INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT, kind TEXT, result_json TEXT, created_at REAL);
"""

RUN_STATUSES = ('queued', 'running', 'paused', 'stopping', 'stopped', 'completed', 'failed')


def _json_default(o):
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    if hasattr(o, 'value') and hasattr(o, 'name'): return o.value     # Enum
    if hasattr(o, '__dict__'): return {k: v for k, v in o.__dict__.items() if not k.startswith('_')}
    return str(o)


def dumps(o) -> str:
    return json.dumps(o, default=_json_default, allow_nan=True)


def pack_arrays(d: dict) -> bytes:
    buf = io.BytesIO(); np.savez(buf, **{k: np.asarray(v) for k, v in d.items()}); return zlib.compress(buf.getvalue(), 6)


def unpack_arrays(b: bytes) -> dict:
    z = np.load(io.BytesIO(zlib.decompress(b)), allow_pickle=True)
    return {k: z[k] for k in z.files}


class Store:
    def __init__(self, path: str = 'runs/mh370.sqlite'):
        self.path = os.path.abspath(path)
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        with self._conn() as c:
            c.execute('PRAGMA journal_mode=WAL')
            c.executescript(SCHEMA)

    @contextmanager
    def _conn(self):
        c = sqlite3.connect(self.path, timeout=30.0, isolation_level=None)
        c.row_factory = sqlite3.Row
        c.execute('PRAGMA busy_timeout=30000'); c.execute('PRAGMA synchronous=NORMAL')
        try:
            yield c
        finally:
            c.close()

    def _exec(self, sql, args=(), many=False):
        for attempt in range(20):
            try:
                with self._conn() as c:
                    cur = c.executemany(sql, args) if many else c.execute(sql, args)
                    return cur.lastrowid
            except sqlite3.OperationalError as e:
                if 'locked' not in str(e) and 'busy' not in str(e): raise
                time.sleep(0.05 * (attempt + 1))
        raise sqlite3.OperationalError('database locked (gave up)')

    def _query(self, sql, args=()):
        with self._conn() as c:
            return [dict(r) for r in c.execute(sql, args).fetchall()]

    # ------------------------------------------------------------------------------------------- experiments / runs
    def create_experiment(self, name, preset, config_yaml: str) -> str:
        eid = 'exp_' + time.strftime('%Y%m%d_%H%M%S') + '_' + uuid.uuid4().hex[:6]
        self._exec('INSERT INTO experiments VALUES (?,?,?,?,?,?)',
                   (eid, name, preset, config_yaml, hashlib.sha256(config_yaml.encode()).hexdigest()[:16], time.time()))
        return eid

    def list_experiments(self):
        return self._query('SELECT id, name, preset, config_hash, created_at FROM experiments ORDER BY created_at DESC')

    def get_experiment(self, eid):
        r = self._query('SELECT * FROM experiments WHERE id=?', (eid,))
        if not r: return None
        import yaml
        d = r[0]; d['config'] = yaml.safe_load(d['config_yaml']); return d

    def create_run(self, experiment_id, replica=0, seed=0, label='', config: dict | None = None) -> str:
        rid = 'run_' + time.strftime('%Y%m%d_%H%M%S') + '_' + uuid.uuid4().hex[:6]
        now = time.time()
        self._exec('INSERT INTO runs(id, experiment_id, replica, seed, label, status, created_at, updated_at, progress, stage, '
                   'config_json) VALUES (?,?,?,?,?,?,?,?,?,?,?)',
                   (rid, experiment_id, replica, seed, label, 'queued', now, now, 0.0, 0, dumps(config or {})))
        self.set_control(rid, 'run')
        return rid

    def claim_run(self, run_id=None, pid=None) -> str | None:
        """Atomically move a queued run (or the given run) to 'running' for this worker; returns its id or None."""
        pid = pid or os.getpid(); now = time.time()
        with self._conn() as c:
            c.execute('BEGIN IMMEDIATE')
            if run_id:
                row = c.execute('SELECT id FROM runs WHERE id=?', (run_id,)).fetchone()
            else:
                row = c.execute("SELECT id FROM runs WHERE status='queued' ORDER BY created_at LIMIT 1").fetchone()
            if not row:
                c.execute('COMMIT'); return None
            c.execute("UPDATE runs SET status='running', pid=?, host=?, started_at=COALESCE(started_at, ?), updated_at=? WHERE id=?",
                      (pid, socket.gethostname(), now, now, row['id']))
            c.execute('COMMIT')
        return row['id']

    def update_run(self, run_id, **kw):
        if 'result' in kw: kw['result_json'] = dumps(kw.pop('result'))
        kw['updated_at'] = time.time()
        cols = ', '.join(f'{k}=?' for k in kw)
        self._exec(f'UPDATE runs SET {cols} WHERE id=?', tuple(kw.values()) + (run_id,))

    def set_status(self, run_id, status, message=None):
        assert status in RUN_STATUSES, status
        kw = {'status': status}
        if message is not None: kw['message'] = message
        if status in ('completed', 'failed', 'stopped'): kw['finished_at'] = time.time()
        self.update_run(run_id, **kw)
        self.add_event(run_id, 'status', {'status': status, 'message': message})

    def get_run(self, run_id):
        r = self._query('SELECT * FROM runs WHERE id=?', (run_id,))
        if not r: return None
        d = r[0]
        d['result'] = json.loads(d['result_json']) if d.get('result_json') else None
        d['config'] = json.loads(d['config_json']) if d.get('config_json') else None
        return d

    def list_runs(self, experiment_id=None, status=None):
        sql = 'SELECT id, experiment_id, replica, seed, label, status, pid, progress, stage, n_stages, message, created_at, updated_at, finished_at FROM runs'
        cond, args = [], []
        if experiment_id: cond.append('experiment_id=?'); args.append(experiment_id)
        if status: cond.append('status=?'); args.append(status)
        if cond: sql += ' WHERE ' + ' AND '.join(cond)
        return self._query(sql + ' ORDER BY created_at', tuple(args))

    # ------------------------------------------------------------------------------------------- stages / particles
    def add_stage(self, run_id, rec: dict, log_z_inc=None):
        self._exec('INSERT OR REPLACE INTO stages VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)',
                   (run_id, rec['stage'], rec.get('t'), rec.get('label'), rec.get('n_temper'), rec.get('ess'), log_z_inc,
                    rec.get('log_z'), rec.get('n_alive'), rec.get('acc_rate'), rec.get('n_families'), rec.get('wall_s'), time.time()))

    def get_stages(self, run_id):
        return self._query('SELECT * FROM stages WHERE run_id=? ORDER BY stage', (run_id,))

    def add_particles(self, run_id, stage, t, arrays: dict):
        self._exec('INSERT OR REPLACE INTO particles VALUES (?,?,?,?,?)', (run_id, stage, t, pack_arrays(arrays), time.time()))

    def particles_at(self, run_id, stage):
        r = self._query('SELECT * FROM particles WHERE run_id=? AND stage=?', (run_id, stage))
        if not r: return None
        d = unpack_arrays(r[0]['blob']); d['t'] = r[0]['t']; d['stage'] = r[0]['stage']; return d

    def latest_particles(self, run_id):
        r = self._query('SELECT stage FROM particles WHERE run_id=? ORDER BY stage DESC LIMIT 1', (run_id,))
        return self.particles_at(run_id, r[0]['stage']) if r else None

    # ------------------------------------------------------------------------------------------- trajectories
    def add_trajectory(self, run_id, kind, *, family=None, weight=None, loglik=None, log_prior=None, n_legs=None,
                       params=None, summary=None, history: dict | None = None, preserved=False) -> int:
        f = lambda x: None if x is None else float(x)
        return self._exec('INSERT INTO trajectories(run_id, kind, family, weight, loglik, log_prior, n_legs, params_json, '
                          'summary_json, history, preserved, created_at) VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',
                          (run_id, kind, family, f(weight), f(loglik), f(log_prior), None if n_legs is None else int(n_legs),
                           dumps(params), dumps(summary or {}), pack_arrays(history) if history else None, int(bool(preserved)), time.time()))

    def get_trajectories(self, run_id, kind=None, family=None, preserved=None, limit=200):
        sql = 'SELECT id, run_id, kind, family, weight, loglik, log_prior, n_legs, params_json, summary_json, preserved, created_at FROM trajectories WHERE run_id=?'
        args = [run_id]
        if kind: sql += ' AND kind=?'; args.append(kind)
        if family: sql += ' AND family=?'; args.append(family)
        if preserved is not None: sql += ' AND preserved=?'; args.append(int(preserved))
        rows = self._query(sql + ' ORDER BY id LIMIT ?', tuple(args) + (int(limit),))
        for r in rows:
            r['params'] = json.loads(r.pop('params_json') or 'null'); r['summary'] = json.loads(r.pop('summary_json') or '{}')
        return rows

    def get_history(self, traj_id):
        r = self._query('SELECT history FROM trajectories WHERE id=?', (traj_id,))
        return unpack_arrays(r[0]['history']) if r and r[0]['history'] else None

    # ------------------------------------------------------------------------------------------- families
    def upsert_family(self, run_id, family, **kw):
        cur = self._query('SELECT * FROM families WHERE run_id=? AND family=?', (run_id, family))
        row = cur[0] if cur else {'run_id': run_id, 'family': family, 'key_json': None, 'first_stage': None, 'last_stage': None,
                                  'status': 'alive', 'killed_by': None, 'mass': None, 'log_evidence': None, 'n_particles': None}
        for k, v in kw.items():
            row[k] = dumps(v) if k in ('key_json', 'killed_by') and not isinstance(v, str) and v is not None else v
        row['updated_at'] = time.time()
        cols = ('run_id', 'family', 'key_json', 'first_stage', 'last_stage', 'status', 'killed_by', 'mass', 'log_evidence', 'n_particles', 'updated_at')
        self._exec(f'INSERT OR REPLACE INTO families({",".join(cols)}) VALUES ({",".join("?" * len(cols))})', tuple(row.get(c) for c in cols))

    def get_families(self, run_id):
        return self._query('SELECT * FROM families WHERE run_id=? ORDER BY mass DESC', (run_id,))

    # ------------------------------------------------------------------------------------------- events
    def add_event(self, run_id, type_, payload=None, level='info'):
        return self._exec('INSERT INTO events(run_id, ts, type, level, payload_json) VALUES (?,?,?,?,?)',
                          (run_id, time.time(), type_, level, dumps(payload or {})))

    def events_since(self, after_id=0, run_id=None, types=None, limit=1000):
        sql = 'SELECT * FROM events WHERE id>?'; args = [after_id]
        if run_id: sql += ' AND run_id=?'; args.append(run_id)
        if types: sql += f' AND type IN ({",".join("?" * len(types))})'; args += list(types)
        rows = self._query(sql + ' ORDER BY id LIMIT ?', tuple(args) + (int(limit),))
        for r in rows: r['payload'] = json.loads(r.pop('payload_json') or '{}')
        return rows

    # ------------------------------------------------------------------------------------------- control
    def set_control(self, run_id, command):
        assert command in ('run', 'pause', 'stop'), command
        self._exec('INSERT OR REPLACE INTO control VALUES (?,?,?)', (run_id, command, time.time()))

    def get_control(self, run_id, flag_dir=None):
        r = self._query('SELECT command, issued_at FROM control WHERE run_id=?', (run_id,))
        cmd, ts = (r[0]['command'], r[0]['issued_at']) if r else ('run', 0.0)
        flag_dir = flag_dir or os.path.join(os.path.dirname(self.path), 'control')
        fp = os.path.join(flag_dir, f'{run_id}.flag')
        try:
            if os.path.exists(fp) and os.path.getmtime(fp) > ts:
                c = open(fp).read().strip().lower()
                if c in ('run', 'pause', 'stop'): cmd = c
        except OSError:
            pass
        return cmd

    # ------------------------------------------------------------------------------------------- checkpoints
    def add_checkpoint(self, run_id, stage, path, nbytes, sha):
        self._exec('INSERT INTO checkpoints VALUES (?,?,?,?,?,?)', (run_id, stage, path, nbytes, sha, time.time()))
        self.update_run(run_id, checkpoint_path=path)

    def latest_checkpoint(self, run_id):
        r = self._query('SELECT * FROM checkpoints WHERE run_id=? ORDER BY created_at DESC LIMIT 1', (run_id,))
        return r[0] if r else None

    # ------------------------------------------------------------------------------------------- resources / analyses
    def add_resource(self, run_id, s: dict):
        self._exec('INSERT INTO resources VALUES (?,?,?,?,?,?,?)', (run_id, time.time(), s.get('cpu_pct'), s.get('rss_mb'),
                                                                   s.get('sys_mem_pct'), s.get('gpu_util'), s.get('gpu_mem_mb')))

    def latest_resources(self, run_id=None, n=1):
        if run_id: return self._query('SELECT * FROM resources WHERE run_id=? ORDER BY ts DESC LIMIT ?', (run_id, n))
        return self._query('SELECT * FROM resources ORDER BY ts DESC LIMIT ?', (n,))

    def add_layer(self, run_id, name, geojson: dict, meta: dict | None = None):
        """Map layers computed for a run (e.g. 'coverage_gaps': ADR-9 convolved-coverage gaps from the coverage model)."""
        self._exec('INSERT OR REPLACE INTO layers VALUES (?,?,?,?,?)', (run_id, name, dumps(geojson), dumps(meta or {}), time.time()))

    def get_layers(self, run_id, name=None):
        sql = 'SELECT * FROM layers WHERE run_id=?'; args = [run_id]
        if name: sql += ' AND name=?'; args.append(name)
        rows = self._query(sql + ' ORDER BY name', tuple(args))
        for r in rows:
            r['geojson'] = json.loads(r['geojson']); r['meta'] = json.loads(r.pop('meta_json') or '{}')
        return rows

    def add_analysis(self, run_id, kind, result):
        return self._exec('INSERT INTO analyses(run_id, kind, result_json, created_at) VALUES (?,?,?,?)', (run_id, kind, dumps(result), time.time()))

    def get_analyses(self, run_id, kind=None):
        sql = 'SELECT * FROM analyses WHERE run_id=?'; args = [run_id]
        if kind: sql += ' AND kind=?'; args.append(kind)
        rows = self._query(sql + ' ORDER BY id', tuple(args))
        for r in rows: r['result'] = json.loads(r.pop('result_json'))
        return rows
