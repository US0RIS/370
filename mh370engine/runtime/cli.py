"""Command line: python -m mh370engine <command> ...  (see docs/engine/RUNTIME_API.md)."""
from __future__ import annotations
import argparse, json, sys


def main(argv=None):
    ap = argparse.ArgumentParser(prog='python -m mh370engine')
    ap.add_argument('--store', default=None, help='SQLite store path (default <repo>/runs/mh370.sqlite)')
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('run', help='launch an experiment (config path or preset letter A-H)')
    p.add_argument('config'); p.add_argument('--foreground', action='store_true'); p.add_argument('--workers', type=int)
    p.add_argument('--store', dest='store2')
    for c in ('pause', 'resume', 'stop'):
        q = sub.add_parser(c); q.add_argument('run_id'); q.add_argument('--store', dest='store2')
        if c == 'resume': q.add_argument('--foreground', action='store_true')
    q = sub.add_parser('status'); q.add_argument('run_id', nargs='?'); q.add_argument('--store', dest='store2')
    q = sub.add_parser('export'); q.add_argument('run_id'); q.add_argument('--geojson', action='store_true', required=True)
    q.add_argument('-o', '--output'); q.add_argument('--store', dest='store2')
    q = sub.add_parser('compare'); q.add_argument('run_ids', nargs='+'); q.add_argument('--store', dest='store2')
    sub.add_parser('presets')
    q = sub.add_parser('data', help='report which engine data caches are present; --fetch builds the missing ones')
    q.add_argument('--fetch', action='store_true', help='run the bootstrap (scripts/bootstrap_data.py)')
    q = sub.add_parser('validate'); q.add_argument('config')
    q = sub.add_parser('schema'); q.add_argument('--write', action='store_true')
    q = sub.add_parser('worker', help='internal: worker process'); q.add_argument('--run'); q.add_argument('--loop', action='store_true')
    q.add_argument('--store', dest='store2')
    a = ap.parse_args(argv)
    store = getattr(a, 'store2', None) or a.store
    from . import api as rt
    from .config import list_presets, validate_config, load_config, config_schema, write_schema
    pr = lambda o: print(json.dumps(o, indent=1, default=str))
    if a.cmd == 'data':
        from .. import bootstrap
        return bootstrap.main([] if a.fetch else ['--check'])
    if a.cmd == 'run':
        try:
            rids = rt.launch(a.config, store=store, detach=not a.foreground, workers=a.workers)
        except rt.DataMissing as e:
            print(f'ERROR: {e}', file=sys.stderr)
            print('Check with "python -m mh370engine data"; build with "python -m mh370engine data --fetch".', file=sys.stderr)
            return 2
        pr({'runs': rids})
    elif a.cmd == 'pause': rt.pause(a.run_id, store); pr({'pause': a.run_id})
    elif a.cmd == 'stop': rt.stop(a.run_id, store); pr({'stop': a.run_id})
    elif a.cmd == 'resume': pr({'resume': a.run_id, 'action': rt.resume(a.run_id, store, detach=not a.foreground)})
    elif a.cmd == 'status': pr(rt.status(a.run_id, store))
    elif a.cmd == 'export':
        out = a.output or f'runs/export/{a.run_id}.geojson'
        fc = rt.export_geojson(a.run_id, out, store); pr({'written': out, 'features': len(fc['features'])})
    elif a.cmd == 'compare': pr(rt.compare(a.run_ids, store))
    elif a.cmd == 'presets': pr(list_presets())
    elif a.cmd == 'validate':
        import yaml
        try:
            load_config(a.config); pr({'valid': True})
        except Exception as e:
            pr({'valid': False, 'errors': str(e)}); return 1
    elif a.cmd == 'schema':
        pr({'written': write_schema()} if a.write else config_schema())
    elif a.cmd == 'worker':
        from .runner import worker_main
        worker_main(store or rt.DEFAULT_STORE, a.run, a.loop)
    return 0


if __name__ == '__main__':
    sys.exit(main())
