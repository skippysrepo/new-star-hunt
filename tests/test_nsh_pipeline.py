"""Offline regression tests for the NSH-1 pipeline, run on the receipts committed in ../results (no network, no working dir)."""
import copy
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / 'results'
sys.path.insert(0, str(ROOT / 'scripts'))
import build_claims as BC  # noqa: E402
import period  # noqa: E402
import stage6_novelty as N6  # noqa: E402
import stage7_finalists as S7  # noqa: E402
import tess_eclipse_summary as T  # noqa: E402
import ztf_blend_all as B  # noqa: E402


def jl(name):
    return [json.loads(line) for line in open(RES / name) if line.startswith('{')]


def blend_rows():
    return jl('ztf_blend_top.jsonl') + jl('ztf_blend_second.jsonl')


def test_blend_verdicts_reproduce_31_on_target():
    rows = blend_rows()
    v = [B.verdict(o['objectid'], o['objects']) for o in rows]
    assert Counter(x['verdict'] for x in v) == Counter(ON_TARGET=31)
    assert [x['verdict'] for x in v] == [o['verdict'] for o in rows]


def test_blend_positive_control_flags_the_eclipsing_neighbour():
    pc = json.load(open(RES / 'blend_positive_control.json'))
    v = B.verdict(pc['objectid'], pc['objects'])
    assert v['verdict'] == 'BLEND_RISK'
    assert max(c['z'] for c in v['contaminants']) > 50


def test_tess_wrong_phase_control_never_confirms():
    v = [T.verdict(r) for r in jl('tess_eb_control9.jsonl')]
    assert len(v) == 17 and {x['verdict'] for x in v} == {'TESS_NOT_SEEN'}


@pytest.mark.parametrize('tier', ['top', 'second'])
def test_tess_summary_recomputes_from_sector_results(tier):
    stored = {s['objectid']: s for s in jl(f'tess_eb_{tier}_summary.jsonl')}
    rows = jl(f'tess_eb_{tier}.jsonl')
    assert rows and all(T.verdict(r) == stored[r['objectid']] for r in rows)


def test_claim_table_rebuilds_from_receipts():
    G = json.load(open(RES / 'eb_confirmed_gaia.json'))
    blend = {o['objectid']: o for o in blend_rows()}
    host = {o['objectid']: o for o in jl('gaia_host.jsonl')}
    nov = {o['objectid']: o for o in jl('eb_novelty_top.jsonl') + jl('eb_novelty_second.jsonl')}
    rows = json.loads(json.dumps(BC.build(G, blend, host, nov), default=str))
    stored = json.load(open(RES / 'final_claims.json'))
    dr4 = '611208300001445'  # its host verdict comes from the later Gaia DR4 cone (published36_host_dr4.jsonl), not these receipts
    drop = lambda rs: [{k: v for k, v in r.items() if k != 'host_dr4'} for r in rs if str(r['objectid']) != dr4]
    assert drop(rows) == drop(stored)
    assert sum(r['claimed'] for r in stored) == 29
    rows = stored
    assert {r['novelty'] for r in rows if r['claimed']} == {'BROKER_ONLY'}


def test_route_a_finalists_are_all_gaia_dr4_variables():
    F = json.load(open(RES / 'stage7_finalists.json'))
    assert [S7._verdict(copy.deepcopy(d)) for d in F] == [d['verdict'] for d in F]
    assert len(F) == 17 and all(d.get('dr4_variable') for d in F) and not any(d['verdict'] == 'NEW' for d in F)


def test_vizier_parse_counts_rows_and_splits_hard_from_soft():
    def table(name, title, rows):
        return f"\n#Table\t{name}: x\n#Name: {name}\n#Title: {title}\n_r\tid\narcsec\t\n---\t---\n" + ''.join(f"{r}\tS\n" for r in rows)
    txt = ('#INFO\tCatalogsExamined=4\n' + table('B/vsx/vsx', 'Variable Star indeX', ['1.20', '3.4'])
           + table('I/355/paramp', 'Astrophysical parameters incl. variability', ['0.10'])
           + table('II/349/ps1', 'Pan-STARRS DR1', ['0.40']) + table('J/X/1/t', 'Eclipsing binaries', [' ']))
    p = N6.parse(txt)
    assert p['examined'] == 4 and p['n_tables_with_rows'] == 3
    assert [(h['table'], h['n'], h['min_sep']) for h in p['hard']] == [('B/vsx/vsx', 2, 1.2)]
    assert [h['table'] for h in p['soft']] == ['I/355/paramp']


def test_distinct_peaks_are_separated():
    f = np.linspace(0.01, 1, 2000)
    pw = np.exp(-((f - 0.3) / 0.01) ** 2) + 0.5 * np.exp(-((f - 0.6) / 0.01) ** 2)
    assert np.allclose(sorted(f[period.distinct_peaks(f, pw, base=100, k=2)]), [0.3, 0.6], atol=0.002)


def test_period_engine_recovers_injected_period_with_consistency_checks():
    rng = np.random.default_rng(1)
    P = 3.217
    D = {}
    for band in ('g', 'r'):
        t = np.sort(rng.uniform(58200, 59800, 400))
        D[band] = (t, 15 + 0.2 * np.sin(2 * np.pi * t / P) + rng.normal(0, 0.01, t.size), np.full(t.size, 0.01))
    v = period.analyse_v2(D)
    assert abs(v['P'] / P - 1) < 1e-3
    assert v['n_checks'] == 4 and v['n_pass'] == 4
    a = period.analyse(*D['g'])
    assert min(abs(a['P'] / P - 1), abs(a['P'] / (2 * P) - 1)) < 1e-3
