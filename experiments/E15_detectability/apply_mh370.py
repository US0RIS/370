"""P6: apply the measured detection / false-positive rates to MH370.
(1) E12 candidate light (SNPP DNB, 18:55:37, VZA 37.4 deg, satellite azimuth ~98 deg, heading ~186-190 deg, B777, moon down).
(2) DMSP F16/F17 OLS passes (E13): contrail (TIR) and lights (VIS).
Writes mh370_implications.json."""
import json
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent
R = json.loads((D / 'results.json').read_text())
E12 = json.loads((D.parent / 'E12_viirs_dnb_direct/likelihood_ratio.json').read_text())
out = {}

# ---------- (1) E12 candidate ----------
f_lo, f_hi = E12['f_ac_per_km2_R5'], E12['f_ac_R5_turnprior_sd60s']          # aircraft density at the candidate
lam_lo, lam_hi = E12['lambda_same_granule_R100_per_km2'], E12['lambda_dark_nights_1_8_Mar_R100_per_km2']   # chance lights z>=12
ph = R['phys_threshold_nW']
pdet = {
    'phys_T0.707_B77x_all': ph['T0.707_B77x_dark'],
    'phys_T0.707_B77x_npp': ph['T0.707_B77x_npp_dark'],
    'phys_T0.707_B77x_sideview': ph['T0.707_B77x_dark_sideview'],
    'phys_T0.707_widebody_npp_vza20_55': ph['T0.707_widebody_npp_dark_vza20_55'],
    'phys_T0.707_widebody_all': ph['T0.707_widebody_dark'],
    'phys_T0.707_all': ph['T0.707_all_dark'],
    'D1_logit_candidate_geometry_2024noise': dict(p_corr=R['logit_D1']['p_candidate'], ci95=R['logit_D1']['p_candidate_95']),
}
# central and envelope: use the stratum closest to the candidate (widebody, SNPP, VZA 20-55) as central;
# envelope = min/max over the CIs listed
cen = pdet['phys_T0.707_B77x_npp']['p_corr']   # aircraft type and satellite matched to the candidate
lo = min(max(v['ci95'][0], 0.0) for v in pdet.values())
hi = max(v['ci95'][1] for v in pdet.values())
rows = []
for nm, P in (('central', cen), ('low', lo), ('high', hi)):
    for fl, f in (('uniform_turn_prior', f_lo), ('tight_turn_prior', f_hi)):
        for ll, lam in (('lambda_same_granule', lam_lo), ('lambda_dark_nights', lam_hi)):
            odds = P * f / lam
            rows.append(dict(pdet=nm, P=P, f=fl, lam=ll, odds_light_is_MH370=odds, P_light_is_MH370=odds / (1 + odds),
                             BF_route_through_pixel=1 + odds))
out['E12'] = dict(pdet_estimates=pdet, P_central=cen, P_envelope=[lo, hi], f_per_km2=[f_lo, f_hi], lambda_per_km2=[lam_lo, lam_hi],
                  table=rows,
                  odds_range=[min(r['odds_light_is_MH370'] for r in rows), max(r['odds_light_is_MH370'] for r in rows)],
                  BF_range=[min(r['BF_route_through_pixel'] for r in rows), max(r['BF_route_through_pixel'] for r in rows)],
                  note='E12 wrote LR = P_det*f/lambda; that is the odds that the light is MH370 rather than a chance light. '
                       'The Bayes factor for "the route passes the pixel" is 1 + P_det*f/lambda (a chance light can be present either way).')
# null result for the whole 18:22-19:41 VIIRS segment (if no light were found): fraction of probability removed
out['VIIRS_null_segment'] = dict(P_det_per_pass=[lo, cen, hi], posterior_factor_if_null=[1 - hi, 1 - cen, 1 - lo])

# ---------- (2) DMSP OLS ----------
p_form = 0.29   # E11: P(contrail forms) at the 22:24 DMSP pass (ERA5, posterior FL distribution)
def g(k):
    v = R.get(k)
    if not v: return None
    a = v['aircraft']; n1 = v['N1']; n2 = v['N2']
    return dict(k=a[0], n=a[1], p=a[2], ci95=[a[3], a[4]], fp=(n1[0] + n2[0]) / max(n1[1] + n2[1], 1), p_corr=v['p_corr'])
ols = dict(proxy_D3OLS_forms=g('d3olsdet_forms'), proxy_D3OLS_forms_clear=g('d3olsdet_forms_clear'), proxy_D3OLS_all=g('d3olsdet_all'),
           I5_D3b_forms=g('d3det_forms'), F16_D4c_water=g('F16_d4c_water20'), F16_D4c_all=g('F16_d4c_all'), F16_D4c_forms=g('F16_d4c_forms'),
           F16_D4v_all=g('F16_d4v_all'))
# upper bound on P(detect | forms) for OLS: the largest 95% upper limit among the direct and proxy tests, minus FP
ub = []
for k in ('proxy_D3OLS_forms', 'F16_D4c_water', 'F16_D4c_all'):
    v = ols.get(k)
    if v and v['n'] >= 10:
        ub.append(max(v['ci95'][1] - v['fp'], 0) / (1 - v['fp']))
p_det_given_form_ub = max(ub) if ub else None
p_det_mh370_ub = p_form * p_det_given_form_ub if ub else None
out['DMSP_OLS'] = dict(tests=ols, P_form_MH370_2224=p_form, P_det_given_form_95upper=p_det_given_form_ub,
                       P_det_MH370_contrail_95upper=p_det_mh370_ub,
                       posterior_factor_null_imaged_region_lower_bound=(1 - p_det_mh370_ub) if ub else None)
# false-alarm burden for the F16/F17 search: number of independent test locations over the imaged posterior
# (E13: positions span ~27.7-10.6 S at F16 and 35-18 S at F17, ~1,900 km long; cross-track spread of the ensemble ~300 km)
fp = ols['F16_D4c_all']['fp'] if ols.get('F16_D4c_all') else None
cells = (1900 * 300) / (15 * 8)
out['DMSP_OLS']['false_alarm_burden'] = dict(test_cells_per_pass=cells, fp_per_cell=fp,
                                             expected_false_contrail_detections_per_pass=cells * fp if fp else None,
                                             note='each cell = 15 km line x 8 km (side lines); heading unknown adds a further look-elsewhere factor of ~10-36')
(D / 'mh370_implications.json').write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
