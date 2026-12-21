"""Generate mh370engine/evidence/registry.yaml from the raw data files (avoids hand transcription).

    python -m mh370engine.evidence.build_registry          # rewrites registry.yaml

Measured values (BTO, BFO, times) are read from data/raw/satcom/sita_su_log_full_gmkf.parquet and cross-checked
against the BigDataMalaysia CSV transcription of the May-2014 release (src/data_io.load_su_log); a mismatch aborts.
Everything that is not read from a file here (sigmas, corrections, radar interpretation, VIIRS coordinates,
coverage PODs) is written with its source and a 'class' of measurement / derived / interpretation / assumption.
"""
from __future__ import annotations
import os, sys, hashlib, datetime as dt
import numpy as np
import pandas as pd
import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(ROOT, 'mh370engine/evidence/registry.yaml')
PARQUET = 'data/raw/satcom/sita_su_log_full_gmkf.parquet'
SCHEMA_VERSION = 1
# Series observations (meta.times) carry t_utc = the time of their LAST element, so that a solver that propagates up
# to obs.t has the state for every element.
# Kinds: an experiment rule 'kind: X' activates every observation of kind X, so observations that must not be
# swept in by such rules (alternative versions of the same fix, uncalibrated or warm-up values, derived duplicates)
# carry their own kind: radar_position_alt, bto_uncalibrated, bfo_warmup, bfo_logon, fuel_derived, coverage_outline.
REGISTRY_VERSION = '2026-12-21.1'

SRC_SU = (f'{PARQUET} (full SITA/Inmarsat SU log, secondary transcription; values cross-checked against '
          'data/raw/inmarsat_*_BigDataMalaysia.csv = May-2014 Inmarsat/DCA release)')
SRC_ATSB_BTO = ('ATSB "MH370 - Definition of Underwater Search Areas" (26 Jun 2014, updated Aug 2014); '
                'ATSB BTO note Dec 2014 (data/raw/docs/atsb_bto_dec2014.pdf): log-on burst corrections and sigmas')
SRC_FACTUAL = 'Malaysian ICAO Annex 13 Safety Investigation Team, Factual Information (8 Mar 2015), data/raw/docs/factual_information_2015.pdf'


def sha(path):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, path), 'rb') as f:
        h.update(f.read())
    return h.hexdigest()[:16]


def iso(t):
    return (dt.datetime(2014, 3, 7, tzinfo=dt.timezone.utc) + dt.timedelta(seconds=float(t))).strftime('%Y-%m-%dT%H:%M:%S.%fZ')[:-4] + 'Z'


def secs(h, m, s, day=7):
    return (day - 7) * 86400 + h * 3600 + m * 60 + s


def su_log():
    d = pd.read_parquet(os.path.join(ROOT, PARQUET))
    t0 = pd.Timestamp('2014-03-07', tz='UTC')
    d['t'] = (pd.to_datetime(d.time) - t0).dt.total_seconds().round(3)
    return d[(d.ocean_region == 'IOR') & (d.t > secs(18, 24, 0))].copy()


def cross_check(rows):
    """Compare BTO/BFO values with the BigDataMalaysia CSV (May-2014 release)."""
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    cwd = os.getcwd(); os.chdir(ROOT)
    try:
        from data_io import load_su_log
        ref = load_su_log()
    finally:
        os.chdir(cwd)
    raw = ''.join(open(os.path.join(ROOT, f'data/raw/inmarsat_{k}_BigDataMalaysia.csv')).read().replace('\r', '\n')
                  for k in ('pretakeoff', 'posttakeoff'))
    bad = []
    for t, bto, bfo in rows:
        r = ref[np.abs(ref.t - t) < 0.002]
        if r.empty:
            bad.append((t, 'missing in CSV')); continue
        if np.all(np.isnan(r.bto.values)) and np.all(np.isnan(r.bfo.values)):
            # merged fields in the transcription (e.g. '... Acknowledge -2 49660'): check the raw line text
            hhmmss = iso(t)[11:23]
            line = next((x for x in raw.split('\n') if hhmmss in x and 'Channel RX' in x), '')
            if not (f'{bfo:.0f} {bto:.0f}' in line or (f',{bfo:.0f},' in line and f'{bto:.0f}' in line)):
                bad.append((t, 'merged CSV fields do not match', line))
            continue
        if bto is not None and not np.isclose(np.nanmax(r.bto.values), bto):
            bad.append((t, 'bto', bto, r.bto.values.tolist()))
        if bfo is not None and not np.any(np.isclose(r.bfo.values, bfo)):
            bad.append((t, 'bfo', bfo, r.bfo.values.tolist()))
    return bad


def obs(**kw):
    kw.setdefault('t_sigma', 0.0)
    kw.setdefault('depends_on', [])
    kw.setdefault('meta', {})
    kw.setdefault('notes', '')
    kw.setdefault('tol_sigma', 3.0)
    return kw


def build():
    d = su_log()
    R = []
    get = lambda t: d[np.abs(d.t - t) < 0.002].iloc[0]

    # ------------------------------------------------------------------ ADS-B (measurement)
    R.append(obs(id='ADSB-172018', kind='radar_position', class_='measurement', t_utc=iso(1394212818 - 1394150400),
                 value={'lat': 6.90314, 'lon': 103.57, 'alt_ft': 35000, 'course_deg': 28, 'gs_kt': 472},
                 sigma={'along_m': 300.0, 'cross_m': 300.0, 'axis_deg': 28.0}, model='radar_position',
                 source='data/raw/adsb/sladen_all-combined.csv (FR24 via P. Sladen), last ADS-B position (epoch 1394212818)',
                 confidence='established', mode='off', group='adsb',
                 notes='Before the diversion; the engine starts at 18:22 by default, so this is off. ADS-B position '
                       'sigma ~0.3 km is an assumption (FR24 resampling and latency).'))
    # ------------------------------------------------------------------ radar
    from mh370engine.physics.geo import gc_dest
    mek = (6.503889, 96.491111)
    la, lo = gc_dest(mek[0], mek[1], 296.0, 10 * 1852.0)
    R.append(obs(id='RADAR-182212', kind='radar_position', class_='interpretation', t_utc=iso(secs(18, 22, 12)),
                 t_sigma=1.0, value={'lat': round(float(la), 5), 'lon': round(float(lo), 5)},
                 sigma={'along_m': 3.0 * 1852, 'cross_m': 2.0 * 1852, 'axis_deg': 296.0}, model='radar_position',
                 source=SRC_FACTUAL + ' s1.1.3(a): "the primary target ended at 10Nm after MEKAR at 1822.12"; '
                        'ATSB 2017 Table 3. MEKAR 6.503889N 96.491111E (OpenNav via github huming0618/mh370-data; secondary). '
                        'Direction after MEKAR on N571 taken as 296 deg true (Ulich, as summarised by mh370map.com).',
                 confidence='established', mode='prob', group='radar',
                 notes='Position = MEKAR + 10 NM along 296 deg. sigma along 3 NM / cross 2 NM is an assumption for '
                       '"approximately 10 NM" in an official text that gives no coordinates.'))
    R.append(obs(id='RADAR-182212-NDA', kind='radar_position_alt', class_='interpretation', t_utc=iso(secs(18, 22, 12)),
                 t_sigma=1.0, value={'lat': round(float(la), 5), 'lon': round(float(lo), 5)},
                 sigma={'along_m': 1.5 * 1852, 'cross_m': 1.5 * 1852, 'axis_deg': 296.0}, model='radar_position',
                 source='Ulich (live stream 13 Dec 2026, as summarised by mh370map.com, fetched 2026-12-21): the 18:22:12 '
                        'position is confirmed to 1-2 NM by radar data under NDA (checked against UAE343). '
                        'V. Iannello blog posts 2026-12-13/15 (radiantphysics.com): NOT ACCESSIBLE from this environment (HTTP 403).',
                 confidence='candidate', mode='off', depends_on=['RADAR-182212'], group='radar',
                 notes='Same fix with the tighter, privately-confirmed uncertainty (1.5 NM). It refines '
                       'RADAR-182212; the loader refuses activating both. The underlying data are not public.'))
    R.append(obs(id='RADAR-1822-ASHTON', kind='radar_position_alt', class_='measurement', t_utc=iso(secs(18, 22, 0)),
                 t_sigma=30.0, value={'lat': 6.5, 'lon': 96.5}, sigma=1.0 * 1852 + 0.0, model='radar_position',
                 source='Ashton et al. 2015 (J. Navigation 68(1)) s6.1: "N06 30, E096 30" (whole arc-minutes)',
                 confidence='established', mode='off', depends_on=['RADAR-182212'], group='radar',
                 notes='Rounded to 1 arc-min (sigma ~1 NM incl. rounding); same event as RADAR-182212.'))
    R.append(obs(id='RADAR-180259-PERAK', kind='radar_position', class_='interpretation', t_utc=iso(secs(18, 2, 59)),
                 value={'lat': 5.68, 'lon': 98.94}, sigma=5.0 * 1852, model='radar_position',
                 source=SRC_FACTUAL + ' s1.1.3(a) ("over Pulau Perak at 1802:59"); island position, not a radar value',
                 confidence='established', mode='off', group='radar',
                 notes='Before the default start (18:22); island location used as position (sigma 5 NM assumption).'))

    # ------------------------------------------------------------------ BTO
    btos = [  # (t, raw, correction us, sigma, note)
        (secs(18, 25, 27.421), -4600, 62, 'R600 log-on request: -4600 us R600 offset'),
        (secs(18, 25, 34.461), -5 * 7820, 43, 'anomalous R1200 log-on acknowledge: N=5 x 7820 us'),
        (secs(18, 27, 3.905), 0, 29, ''), (secs(18, 27, 4.405), 0, 29, ''), (secs(18, 27, 8.404), 0, 29, ''),
        (secs(18, 28, 5.904), 0, 29, ''), (secs(18, 28, 14.904), 0, 29, ''),
        (secs(19, 41, 2.906), 0, 29, 'arc 2'), (secs(20, 41, 4.904), 0, 29, 'arc 3'),
        (secs(21, 41, 26.905), 0, 29, 'arc 4'), (secs(22, 41, 21.906), 0, 29, 'arc 5'),
        (secs(0, 10, 59.928, 8), 0, 29, 'arc 6'),
        (secs(0, 19, 29.416, 8), -4600, 62, 'arc 7, R600 log-on request: -4600 us'),
        (secs(0, 19, 37.443, 8), -4 * 7820, 43, 'arc 7, anomalous R1200 log-on acknowledge: N=4 x 7820 us'),
    ]
    chk = []
    for t, corr, sg, note in btos:
        r = get(t)
        raw = float(r.burst_timing_offset_microseconds)
        chk.append((t, raw, float(r.frequency_offset_hz)))
        hh = iso(t)[11:19].replace(':', '')
        dep = []
        R.append(obs(id=f'BTO-{hh}', kind='bto', class_='measurement', t_utc=iso(t), value=raw + corr, sigma=float(sg),
                     model='bto', source=SRC_SU + '; corrections/sigma: ' + SRC_ATSB_BTO, confidence='established',
                     mode='prob', group='satcom',
                     meta={'raw_us': raw, 'correction_us': corr, 'channel': str(r.channel_name), 'su': str(r.su_type)[:40],
                           'bias_us': -495679.0},
                     notes=note + (' Boeing SIR App. 1.6E lists 18,440 us for this burst (vs 18,400 here): noted, not used.'
                                   if t == secs(0, 19, 29.416, 8) else '')))
    t = secs(18, 28, 10.260); r = get(t)
    R.append(obs(id='BTO-182810-T', kind='bto_uncalibrated', class_='measurement', t_utc=iso(t),
                 value=float(r.burst_timing_offset_microseconds), sigma=62.0, model='bto', source=SRC_SU,
                 confidence='established', mode='off', group='satcom',
                 meta={'raw_us': float(r.burst_timing_offset_microseconds), 'channel': str(r.channel_name)},
                 notes='T1200 channel BTO (7540 us): no published calibration for T-channel bursts; unusable (off).'))

    # ------------------------------------------------------------------ BFO (R-channel, single values)
    bfos = [(secs(18, 28, 5.904), 'prob', ''), (secs(18, 28, 14.904), 'prob', ''),
            (secs(19, 41, 2.906), 'prob', 'arc 2'), (secs(20, 41, 4.904), 'prob', 'arc 3'),
            (secs(21, 41, 26.905), 'prob', 'arc 4'), (secs(22, 41, 21.906), 'prob', 'arc 5'),
            (secs(0, 10, 59.928, 8), 'prob', 'arc 6'),
            (secs(18, 25, 27.421), 'off', 'log-on request after power-up: OCXO warm-up suspected (ATSB 2014)'),
            (secs(18, 25, 34.461), 'off', 'log-on acknowledge after power-up: 273 Hz, warm-up transient'),
            (secs(18, 27, 3.905), 'off', 'post-log-on, OCXO warm-up suspected (E05 excludes)'),
            (secs(18, 27, 4.405), 'off', 'post-log-on, OCXO warm-up suspected'),
            (secs(18, 27, 8.404), 'off', 'post-log-on, OCXO warm-up suspected')]
    for t, mode, note in bfos:
        r = get(t); hh = iso(t)[11:19].replace(':', '')
        R.append(obs(id=f'BFO-{hh}', kind='bfo' if mode == 'prob' else 'bfo_warmup', class_='measurement', t_utc=iso(t), value=float(r.frequency_offset_hz),
                     sigma=7.0, model='bfo', source=SRC_SU + '; sigma 7 Hz and bias 150 Hz: ATSB Jun 2014 / DSTG 2016',
                     confidence='established', mode=mode, group='satcom',
                     meta={'bias_hz': 150.0, 'channel': str(r.channel_name)}, notes=note))
    # T-channel 18:28:10 series
    tc = d[(d.channel_name.str.startswith('IOR-T1200')) & (np.abs(d.t - secs(18, 28, 10.6)) < 1.0) & d.frequency_offset_hz.notna()]
    R.append(obs(id='BFO-182810-T', kind='bfo', class_='measurement', t_utc=iso(tc.t.iloc[-1]),
                 value=tc.frequency_offset_hz.astype(float).tolist(), sigma=7.0, model='bfo', source=SRC_SU,
                 confidence='established', mode='prob', group='satcom',
                 meta={'times': tc.t.astype(float).round(3).tolist(), 'n_eff': 1, 'bias_hz': 150.0},
                 notes='Six T-channel bursts within 0.8 s (one message): one effective observation (n_eff = 1).'))
    # C-channel call series (18:40 and 23:14)
    for (ta, tb, oid, afc_sig, note) in [
            (secs(18, 39, 50), secs(18, 41, 0), 'BFO-1840-CALL', 3.0, '18:39:55-18:40:56 unanswered ground-to-air call'),
            (secs(23, 13, 55), secs(23, 15, 10), 'BFO-2314-CALL', 3.0, '23:14:00-23:15:02 unanswered ground-to-air call')]:
        cc = d[(d.channel_name.str.contains('-21000')) & (d.t >= ta) & (d.t <= tb) & d.frequency_offset_hz.notna()]
        R.append(obs(id=oid, kind='bfo', class_='measurement', t_utc=iso(cc.t.iloc[-1]),
                     value=cc.frequency_offset_hz.astype(float).tolist(), sigma=7.0, model='bfo', source=SRC_SU,
                     confidence='established', mode='prob', group='satcom',
                     meta={'times': cc.t.astype(float).round(3).tolist(), 'n_eff': 2, 'afc_sigma': 3.0, 'bias_hz': 150.0,
                           'channels': sorted(set(cc.channel_name.astype(str)))},
                     notes=note + f' ({len(cc)} C-channel BFO values). Treated as ~2 effective observations '
                           '(n_eff = 2): the values are 0.1-10 s apart, share the oscillator state, the df_sat+df_AFC '
                           'error (interpolated between ATSB table epochs: afc_sigma 3 Hz, common to the series) and '
                           'the aircraft state; their scatter (1-2 Hz) is quantisation-level and much smaller than '
                           'the 7 Hz model-error budget, so 30-60 values are not 30-60 independent measurements. '
                           'n_eff = 2 because the series spans ~1 min (start and end of the call). C-channel BFOs are '
                           'measured on a different channel unit; ATSB/DSTG did not use them (the ATSB June 2014 '
                           'report predates their release); per-channel offset not independently calibrated.'))
    # 00:19 log-on BFOs (descent)
    R.append(obs(id='BFO-0019-LOGON', kind='bfo_logon', class_='interpretation', t_utc=iso(secs(0, 19, 37.443, 8)),
                 value=[float(get(secs(0, 19, 29.416, 8)).frequency_offset_hz), float(get(secs(0, 19, 37.443, 8)).frequency_offset_hz)],
                 sigma=4.3, model='bfo_logon', source=SRC_SU + '; model: Holland 2017 (arXiv 1702.02432, '
                 'data/raw/docs/holland_bfo_descent_arxiv1702.02432.pdf) Hypothesis 1 offsets [17,136] / [17,130] Hz; '
                 'ATSB 2016 (BFO noise 4.3 Hz)',
                 confidence='reproduced', mode='diag', group='satcom_eof',
                 meta={'times': [secs(0, 19, 29.416, 8), secs(0, 19, 37.443, 8)], 'offset_bounds': [[17.0, 136.0], [17.0, 130.0]],
                       'bias_hz': 150.0},
                 notes='Descent/transient interpretation (ATSB 2016/2017, Holland 2017): 00:19:29 descending '
                       '~3,900-14,800 fpm, 00:19:37 ~14,800-25,300 fpm. Optional; default diag. Requires tier-2 EOF.'))

    bad = cross_check([(t, b, f) for t, b, f in chk])
    if bad:
        raise SystemExit(f'cross-check against the May-2014 CSV failed: {bad}')

    # ------------------------------------------------------------------ log-on / power events
    R.append(obs(id='LOGON-182527', kind='logon', class_='measurement', t_utc=iso(secs(18, 25, 27.421)),
                 value='log-on request (SDU power-up)', sigma=None, model='logon', source=SRC_SU, confidence='established',
                 mode='diag', group='logon', meta={'type': 'power_restore'},
                 notes='SDU power restored ~18:24-18:25 (ATSB 2014). No trajectory likelihood by itself.'))
    R.append(obs(id='LOGON-001929', kind='logon', class_='measurement', t_utc=iso(secs(0, 19, 29.416, 8)),
                 value='SDU-initiated log-on request after loss of power (APU)', sigma=None, model='logon', source=SRC_SU +
                 '; interpretation: ATSB 2015 (APU ~1 min + SDU ~2 min 40 s), Malaysian SIR 2018 (APU ~1 min + SDU ~1 min, '
                 'MEFE ~00:17:30)', confidence='reproduced', mode='prob', group='logon',
                 meta={'type': 'eof_logon', 'delay_range_s': [100.0, 240.0], 'edge_sigma_s': 10.0},
                 notes='t_logon - t_MEFE in [100, 240] s and airborne at 00:19:29. APU endurance ~14 min (SIR 2018).'))
    # ------------------------------------------------------------------ unanswered calls (time markers)
    for oid, t, note in [('CALL-1840', secs(18, 39, 55.354), 'BFO-1840-CALL'), ('CALL-2314', secs(23, 14, 0.904), 'BFO-2314-CALL')]:
        R.append(obs(id=oid, kind='call', class_='measurement', t_utc=iso(t), value='unanswered ground-to-air telephone call',
                     sigma=None, model='logon', source=SRC_SU, confidence='established', mode='off', group='logon',
                     meta={'type': 'marker'},
                     notes=f'Marker only (SDU logged on and powered). The BFO information is in {note}.'))
    # ------------------------------------------------------------------ fuel (derived)
    R.append(obs(id='FUEL-MEFE', kind='fuel_derived', class_='derived', t_utc=None, value=secs(0, 17, 30, 8), sigma=60.0,
                 model='fuel_mefe', source='Derived from the 00:19:29 log-on (APU start + SDU boot ~2 min): Malaysian '
                 'SIR 2018 (MEFE ~00:17:30); ATSB 2015/2017', confidence='reproduced', mode='off',
                 depends_on=['LOGON-001929'], group='fuel',
                 notes='Derived, NOT a measurement: second-engine flameout ~00:17:30 +- 60 s. Alternative to LOGON-001929 '
                       '(the loader refuses activating both).'))
    R.append(obs(id='LIMITS-PHYS', kind='limits', class_='assumption', t_utc=None, value='physics validity', sigma=None,
                 model='limits', source='mh370engine/traj/propagator.py flags (B777 limits, physics/b777.py)',
                 confidence='established', mode='hard', group='physics',
                 notes='Rejects trajectories that exceed MMO/VMO, the max altitude for weight, or bank > 35 deg before MEFE.'))
    # ------------------------------------------------------------------ VIIRS
    R.append(obs(id='VIIRS-185537', kind='viirs_light', class_='measurement', t_utc=iso(secs(18, 55, 37.0)), t_sigma=0.5,
                 value={'lat': 5.36855, 'lon': 94.12915, 'radiance_nW_cm2_sr': 0.99, 'snr': 11.3},
                 sigma=0.93, model='viirs_light',
                 source='Ulich & Bodin 2026 (unpublished; reported by The Australian 11 Dec 2026 and summarised by '
                        'mh370map.com/mh370-satellite-light, fetched 2026-12-21: light 5.3686N 94.1292E, 37.4 deg off '
                        'vertical, satellite to the east). Pixel coordinates 5.36855N 94.12915E from the task brief. '
                        'Suomi NPP VIIRS DNB granule VNP02DNB.A2014066.1854 not obtained (Earthdata login).',
                 confidence='candidate', mode='diag', group='viirs',
                 meta={'p0': 0.5, 'p_det': 0.75, 'rho_bg_km2': 1.1e-4,
                       'geometry': {'view_zenith_deg': 37.4, 'sat_azimuth_deg': 98.0, 'slant_range_km': 1049.0}},
                 notes='Candidate sighting (not peer reviewed; an independent check rated it much weaker; ~1 in 6 open-sea '
                       'patches of ~22 km nearby has a speck as bright). Default diag; enable explicitly.'))
    # ------------------------------------------------------------------ coverage layers
    from mh370engine.obs.coverage import LAYERS
    cov_src = {
        'p2': 'experiments/E08_search_coverage/coverage_mask_0p005.npz (AusSeabed L3 mosaics of the 2014-17 search)',
        'bf14': 'data/raw/search_coverage/bluefin-21-2014.geojson (ATSB-published Bluefin-21 area, 2014)',
        'oi18': 'data/raw/search_coverage/oi-2018-coverage-traced.geojson kind=covered (lilani-dk tracing of MOT updates #10/#18; see lilani-dk_oi-2018-traced_PROVENANCE.md)',
        'oi18u': 'data/raw/search_coverage/oi-2018-coverage-traced.geojson kind=reported-unmapped',
        'oi18c': 'data/raw/search_coverage/caption_oi-2018-outline.geojson (community KML outline)',
        'oi25': 'data/raw/search_coverage/oi-2025-ship.geojson ship-footprint (AIS-derived, approximate)',
        'oi26': 'data/raw/search_coverage/oi-2026-ship.geojson ship-footprint (AIS-derived, approximate)'}
    cov_mode = {'p2': 'prob', 'bf14': 'prob', 'oi18': 'prob', 'oi18u': 'off', 'oi18c': 'off', 'oi25': 'prob', 'oi26': 'prob'}
    cov_dep = {}   # oi18c is an outline of oi18 (kind coverage_outline); never activate both
    for k, spec in LAYERS.items():
        R.append(obs(id=f'COV-{k.upper()}', kind='coverage_outline' if k == 'oi18c' else 'coverage', class_='derived' if spec['cls'] != 'confirmed_sonar' else 'measurement',
                     t_utc=None, value={'layer': k}, sigma=None, model='coverage', source=cov_src[k],
                     confidence={'confirmed_sonar': 'established', 'nominal_boundary': 'established',
                                 'traced_derived': 'reproduced'}.get(spec['cls'], 'speculative'),
                     mode=cov_mode[k], depends_on=cov_dep.get(k, []), group='coverage',
                     meta={'class': spec['cls'], 'pod': spec['pod'], **({'pod_range': list(spec['pod_range'])} if 'pod_range' in spec else {}),
                           'coverage_mode': 'probabilistic', 'min_gap_m': 200.0, 'offset_sigma_km': 2.0, 'field_radius_km': 0.3},
                     notes={'oi18u': 'Known gap (not covered by 27 May 2018); kept for display; POD 0.',
                            'oi18c': 'Outer envelope of oi18 (duplicate information): off.',
                            'oi25': 'AIS-derived "probably searched" footprint: POD 0.5 assumption.',
                            'oi26': 'AIS-derived footprint of the 2026 work: POD 0.5 assumption.'}.get(k, 'PODs are assumptions, see CONSTRAINTS.md.')))
    # ------------------------------------------------------------------ debris (registered, not modelled)
    deb = pd.read_csv(os.path.join(ROOT, 'data/raw/docs/debris_finds_gmkf.csv'))
    for _, r in deb.iterrows():
        R.append(obs(id=f'DEBRIS-{r.object_id}', kind='debris', class_='measurement', t_utc=None,
                     value={'lat': float(r.latitude_deg), 'lon': float(r.longitude_deg), 'found': str(r.discovery_start),
                            'description': str(r.description), 'classification': str(r.official_classification)},
                     sigma=None, model='debris_drift', source='data/raw/docs/debris_finds_gmkf.csv (row %d; %s)' % (r.source_row, r.official_reference if isinstance(r.official_reference, str) else 'no official reference'),
                     confidence='established' if r.official_classification == 'confirmed' else ('reproduced' if 'likely' in str(r.official_classification) else 'speculative'),
                     mode='off', group='debris',
                     notes='Drift likelihood NOT modelled (placeholder raises NotImplementedError if enabled).'))
    return R


def main():
    R = build()
    ids = [r['id'] for r in R]
    assert len(ids) == len(set(ids)), 'duplicate ids'
    for r in R:
        r['class'] = r.pop('class_')
    doc = {'schema_version': SCHEMA_VERSION, 'registry_version': REGISTRY_VERSION,
           'generated_by': 'python -m mh370engine.evidence.build_registry',
           'time_reference': 't_utc ISO-8601; the loader converts to seconds since 2014-03-07T00:00Z',
           'inputs': {PARQUET: sha(PARQUET), 'data/raw/docs/debris_finds_gmkf.csv': sha('data/raw/docs/debris_finds_gmkf.csv')},
           'observations': R}
    with open(OUT, 'w') as f:
        f.write('# MH370 engine evidence registry. GENERATED - edit build_registry.py, not this file.\n')
        yaml.safe_dump(doc, f, sort_keys=False, allow_unicode=True, width=120)
    print(f'wrote {OUT}: {len(R)} observations')


if __name__ == '__main__':
    main()
