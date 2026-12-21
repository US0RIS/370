"""Build the compact float32 ERA5 cube used by mh370engine.physics.atmosphere from the cached ERA5 subsets
data/cache/era5_{u,v,t,z}_2014030{7,8}.nc (downloaded by src/fetch_era5.py). Writes data/cache/era5_cube_f32.npz.

    python scripts/fetch_era5_cube.py [--force]
"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from mh370engine.physics.atmosphere import build_cube, DEFAULT_CUBE  # noqa: E402

if __name__ == '__main__':
    if os.path.exists(DEFAULT_CUBE) and '--force' not in sys.argv:
        print(f'{DEFAULT_CUBE} exists (use --force to rebuild)')
    else:
        build_cube(DEFAULT_CUBE)
        print('wrote', DEFAULT_CUBE)
