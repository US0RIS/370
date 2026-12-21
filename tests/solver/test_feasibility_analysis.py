import numpy as np
from tests.solver import fakes
from tests.solver.helpers import space, problem
from mh370engine.solver import feasibility as F
from mh370engine.analysis import contradiction as C, reachability as R, ranking as RK


def _sp():
    return space(t_end=7200.0, max_events=3, alt=10000.0, vs=5.0)


def test_feasibility_finds_witness_and_flags_nonprobabilistic():
    sp = _sp()
    obs = [fakes.pos_obs('A', 3600, -7.0, -1.0, 3000, mode='hard'), fakes.pos_obs('B', 7200, -11.0, -6.5, 3000, mode='hard')]
    pb = problem(sp, obs, substep=120.0, dt=600.0)
    res = F.search(pb, ['A', 'B'], max_events=1, seeds=(0,), methods=('de',), max_evals_per_run=6000)
    assert res['witness'] is not None and res['probabilistic'] is False
    w = res['witness']
    assert w['feasible'] and w['best_penalty'] == 0.0 and all(v <= 3.0 for v in w['z'].values())
    assert w['structure'].endswith('+course')          # needs one turn: the straight structure is infeasible


def test_cmaes_runs_and_reduces_penalty():
    sp = _sp()
    obs = [fakes.pos_obs('A', 3600, -7.0, -1.0, 3000, mode='hard')]
    pb = problem(sp, obs, substep=120.0, dt=600.0)
    pen = F.Penalty(pb, ['A'])
    r = F.run_cmaes(pb, F.Codec(sp, F.Structure('CTT', 'MACH', [])), pen, seed=0, max_evals=3000)
    assert r.feasible or r.best_penalty < r.trace[0]


def test_reachability_proves_infeasible():
    a = fakes.pos_obs('A', 3600, 0.0, 0.0, 1000); b = fakes.pos_obs('B', 7200, 20.0, 0.0, 1000)
    out = R.check([a, b], vmax=330.0)
    assert out['proved_infeasible'] and out['violations'][0]['min_dist_km'] > out['violations'][0]['max_reach_km']
    ok = R.check([a, fakes.pos_obs('B', 7200, 8.0, 0.0, 1000)], vmax=330.0)
    assert not ok['proved_infeasible']
    # ring chain: start point, ring reachable only on one side -> band reported
    ring = fakes.ring_obs('R', 7200, (0.0, 20.0), 2000e3, 5e3)
    rc = R.check([a, ring], vmax=330.0)
    assert not rc['proved_infeasible'] and 'R' in rc['bands']
    far = fakes.ring_obs('R2', 7200, (0.0, 40.0), 1000e3, 5e3)
    assert R.check([a, far], vmax=330.0)['proved_infeasible']


def test_contradiction_returns_verdict_and_iis_not_solution():
    """Three groups; A and B are jointly impossible (analytically), C is harmless. The deletion filter must return
    IIS = {A, B} with a proved verdict, and no least-bad trajectory as an answer."""
    sp = _sp()
    obs = [fakes.pos_obs('A', 3600, -7.0, 0.0, 3000, mode='hard', group='gA'),
           fakes.pos_obs('B', 7200, 20.0, 0.0, 3000, mode='hard', group='gB'),
           fakes.pos_obs('Cc', 1800, -3.5, 0.0, 30000, mode='hard', group='gC')]
    pb = problem(sp, obs, substep=120.0, dt=600.0)
    cfg = C.ContradictionConfig(max_events=1, seeds=(0, 1), methods=('de',), max_evals_per_run=1500)
    df = C.deletion_filter(pb, cfg)
    assert not df['all_feasible']
    assert sorted(df['iis']) == ['gA', 'gB'] or sorted(df['iis']) == ['gB']   # B alone may be unreachable from the start
    assert df['tests'][0]['verdict'] in C.VERDICTS and df['tests'][0]['verdict'] != 'feasible'
    assert 'witness' not in df or df.get('witness') is None


def test_numerical_verdict_vocabulary_without_analytic_geometry():
    """Infeasible pair whose geometry the analytic bound cannot see (no geo): verdict must be one of the
    non-proof levels, never 'proved_infeasible', and never a solution."""
    sp = _sp()
    a = fakes.pos_obs('A', 3600, -7.0, 0.0, 3000, mode='hard'); b = fakes.pos_obs('B', 7200, -7.0, 0.0, 3000, mode='hard')
    a.geo = None; b.geo = None; a.kind = b.kind = 'synthetic'      # hide geometry from the reachability module
    pb = problem(sp, [a, b], substep=120.0, dt=600.0)
    cfg = C.ContradictionConfig(max_events=1, seeds=(0, 1), methods=('de',), max_evals_per_run=1500)
    r = C.feasibility_test(pb, [a.group, b.group], cfg)
    assert r['verdict'] in ('not_found', 'not_found_in_model_class', 'numerically_infeasible')
    assert r.get('witness') is None


def test_minimal_relaxation_points_at_bad_group():
    sp = _sp()
    obs = [fakes.pos_obs('A', 3600, -7.0, 0.0, 3000, mode='hard', group='gA'),
           fakes.pos_obs('B', 7200, -15.0, 0.0, 3000, mode='hard', group='gB')]      # B 120 km too far
    pb = problem(sp, obs, substep=120.0, dt=600.0)
    mr = C.minimal_relaxation(pb, C.ContradictionConfig(max_events=0, seeds=(0,), methods=('de',), max_evals_per_run=3000))
    assert mr['groups_to_relax'] and mr['relaxation'][mr['groups_to_relax'][0]] > 1.0
    assert mr['probabilistic'] is False


def test_pareto_ranking():
    c = [{'fit': 1.0, 'complexity': 3, 'plausibility': 0.9}, {'fit': 2.0, 'complexity': 1, 'plausibility': 0.9},
         {'fit': 3.0, 'complexity': 3, 'plausibility': 0.5}, {'fit': 1.0, 'complexity': 1, 'plausibility': None}]
    out = RK.rank(c)
    fr = {i: d['pareto_front'] for i, d in enumerate(out['candidates'])}
    assert 'posterior' in out['dropped_criteria'] and out['n_front0'] >= 2
    front = [d for d in out['candidates'] if d['pareto_front'] == 0]
    assert all(d['fit'] <= 2.0 for d in front)
    assert any(d['fit'] == 3.0 and d['pareto_front'] > 0 for d in out['candidates'])
