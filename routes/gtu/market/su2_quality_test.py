"""Контроли 6fe6 и проверки загрузки на вымышленных рядах FIXTURE (решатель не вызывается)."""
import hashlib
import json

import pytest
import su2_quality as quality
from test_su2_v3_verdict import write_run_dir


def write(path, obj):
    path.write_text(json.dumps(obj), encoding='utf-8')


def test_real_6fe6_controls():
    rows = quality.reference()['controls_from_published_aggregates']
    assert [r['verdict_v32'] for r in rows] == ['success','established','reached_base']
    assert [r['imbalance_pct'] for r in rows] == pytest.approx([0.488741,1.407878,5.991163], abs=1e-6)
    assert [r['line_v32']['success'] for r in rows] == [4,1,0]


def test_midpoint_history_and_line(tmp_path):
    # FIXTURE — отдельный вымышленный ряд и его стратегия; геометрическая постановка берётся из заданий.
    merged, stages = quality.baseline()
    spec = dict(quality.load(quality.HERE/'su2_midpoints_jobs.json')['input']['points'][0])
    wheel = spec['stage']
    stage = stages[wheel]
    label = quality.l3_line.point_label(spec['pfrac'])
    folder = tmp_path/wheel/label
    target = spec['p_base_target_Pa']
    n = 1300
    rows = [20, n-20]
    rho = [-4 - 6.2*i/(n-1) for i in range(n)]
    write_run_dir(str(folder), rho, rows[0], [1.3]*n, [-1.2987]*n, [3.2]*n, [0.72]*n, wheel=wheel)
    spec['strategy_sha256'] = hashlib.sha256((folder/'strategy.json').read_bytes()).hexdigest()
    sweep = quality.load(folder/'sweep_summary.json')
    sweep['p_base_target'] = target
    for s, count in zip(sweep['steps'], rows):
        s.update(rows=count, p_out=target, frac=1.0)
    write(folder/'sweep_summary.json',sweep)
    mesh = {'NPOIN':spec['mesh_nodes'], 'md5':spec['mesh_md5']}
    fact = quality.load(folder/'fact_record.json')
    fact.update(wheel=wheel, iter_cap=spec['iter_cap'], mesh=mesh)
    write(folder/'fact_record.json',fact)
    write(folder.parent/'l3_pack_summary.json', dict(stage=wheel, mesh_info=mesh, pfracs=[spec['pfrac']], np=spec['np'],
                                                    cases_sha256=merged['cases_sha256'], setup_sha256=merged['setup_sha256']))
    rec = quality.criteria.evaluate_run_v32(str(folder),stage['args']['pr'],fact['field'])
    assert rec['verdict']=='success'
    values=rec['values']
    point=dict(stage=wheel, label=label, criteria_version='v3.2', pfrac=spec['pfrac'], p_out_Pa=target,
               criteria_v32=rec['criteria'], verdict_v32='success', n_passages=stage['args']['z'], sides=2,
               m_wheel=1.3*2*stage['args']['z'], m_in_passage=1.3,m_out_passage=-1.2987, pr_tt=values['pr_last'],
               eta_tt=values['eta_last'], imbalance_mean=values['imbalance_mean'])
    write(folder/'l3_point.json',point)
    out=quality.verify(tmp_path,spec,merged,stage)
    assert out['point_verified_v32'] and out['wheel_out_signed_kg_s'] < 0
    assert out['line_v32']['checks']['design_inside_line'] and not out['line_v32']['wheel_pass']
    point['m_out_passage'] = -1.0
    write(folder/'l3_point.json',point)
    with pytest.raises(ValueError,match='расход'):
        quality.verify(tmp_path,spec,merged,stage)
    point['m_out_passage'] = -1.2987
    fact['field']['bad_frac'] = 0.1
    write(folder/'fact_record.json', fact)
    failed = quality.criteria.evaluate_run_v32(str(folder), stage['args']['pr'], fact['field'])
    point.update(criteria_v32=failed['criteria'], verdict_v32=failed['verdict'], cmd_one_exit=0)
    write(folder/'l3_point.json', point)
    rejected = quality.verify(tmp_path, spec, merged, stage)
    assert rejected['point_verified_v32'] is False and 'field_physical' in rejected['failed_v32']
    next(folder.glob('*/history_*.csv')).unlink()
    with pytest.raises(ValueError,match='истории'):
        quality.verify(tmp_path,spec,merged,stage)
