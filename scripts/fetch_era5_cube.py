"""Build the compact float32 ERA5 cube used by mh370engine.physics.atmosphere (data/cache/era5_cube_f32.npz).

Superseded by scripts/bootstrap_data.py, which downloads the ERA5 subsets data/cache/era5_{u,v,t,z}_2014030{7,8}.nc
from the public NSF-NCAR mirror if they are missing, builds the cube and checks the checksums. This script now just
runs the bootstrap (all items); --force deletes the cube first so it is rebuilt from the cached subsets.

    python scripts/fetch_era5_cube.py [--force]
"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from mh370engine.bootstrap import main, CACHE  # noqa: E402

if __name__ == '__main__':
    cube = os.path.join(CACHE, 'era5_cube_f32.npz')
    if '--force' in sys.argv and os.path.exists(cube):
        os.remove(cube)
    sys.exit(main([]))
