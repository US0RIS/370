"""Radiometric conversions.

Thermal: OLS TIR (10.5-12.6 um) 8-bit DN, linear in temperature over 190-310 K (NGDC: "256 equally spaced steps",
header thermal offset 190.00 K / scale 0.47 K). T = offset + scale*DN. The OLS calibrates on board on every scan
(hot/cold blackbody), so no further radiometric calibration is applied. The quantisation step 0.47 K is part of
the noise model.

Visible: the night PMT channel is 6-bit (0-63) relative DN under automatic gain control. The NGDC/EOG rule is that the
gain is set to hold cloud reference levels constant under lunar illumination. Absolute radiance is available only
for fixed-gain collections (Elvidge et al. 1999, Remote Sens. Environ. 68:77-88), approximately
    L [1e-10 W cm-2 sr-1 um-1] = DN^(3/2) / 10^(gain_dB/10).
Here this is implemented only as a *relative* normalisation (`vis_relative_radiance`), which needs the per-scan gain
code (native files). EOG GeoTIFFs carry no gain, so their visible DN is used uncalibrated (z-scores only).
"""
from __future__ import annotations

import numpy as np

H = 6.62607015e-34; C = 2.99792458e8; KB = 1.380649e-23
LAM_TIR = 11.5e-6   # effective wavelength used for radiance <-> BT (band 10.5-12.6 um)


def dn_to_k(dn, offset=190.0, scale=120.0 / 255.0):
    return offset + scale * np.asarray(dn, np.float32)


def k_to_dn(T, offset=190.0, scale=120.0 / 255.0):
    return np.clip(np.round((np.asarray(T) - offset) / scale), 0, 255)


def planck(T, lam=LAM_TIR):
    T = np.asarray(T, float)
    return 2 * H * C ** 2 / lam ** 5 / np.expm1(H * C / (lam * KB * T))


def inv_planck(L, lam=LAM_TIR):
    L = np.asarray(L, float)
    return H * C / (lam * KB) / np.log1p(2 * H * C ** 2 / (lam ** 5 * L))


def mixed_bt(T_bg, T_cloud, emissivity_fraction):
    """BT of a pixel where a fraction-weighted emissivity e (= fill_fraction * (1 - exp(-tau_abs))) of a cold
    layer at T_cloud overlies a background at T_bg (single layer, no scattering)."""
    e = np.clip(emissivity_fraction, 0, 1)
    return inv_planck((1 - e) * planck(T_bg) + e * planck(T_cloud))


def vis_relative_radiance(dn, gain_db):
    """Relative radiance after Elvidge et al. (1999); only meaningful for comparisons within one orbit."""
    return np.asarray(dn, float) ** 1.5 / 10 ** (np.asarray(gain_db, float) / 10.0)
