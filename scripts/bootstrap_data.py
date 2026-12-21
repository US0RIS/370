"""Build every data cache the MH370 engine needs from public sources (first run; idempotent).

    python scripts/bootstrap_data.py              # build what is missing, with progress output and checksums
    python scripts/bootstrap_data.py --check      # report only (exit 1 if a required item is missing)
    python scripts/bootstrap_data.py --verify     # re-hash existing files against data/bootstrap_manifest.json
    python scripts/bootstrap_data.py --force      # rebuild everything

See mh370engine/bootstrap.py for the list of items, sources and checksums, and docs/engine/QUICKSTART.md.
"""
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
try:
    from mh370engine.bootstrap import main  # noqa: E402
except ImportError as e:  # a core package is missing: say which and how to fix it
    print(f'[bootstrap] ERROR: {e}. Install the requirements first: python -m pip install -r requirements.txt')
    sys.exit(2)

if __name__ == '__main__':
    sys.exit(main())
