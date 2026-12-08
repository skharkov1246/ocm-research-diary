#!/usr/bin/env python3
"""Проверка точек p115/p105 по собранным историям; без аргумента — контроли пробы 6fe6."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GTU = HERE.parent
DATA = GTU / 'funnel/aws/l3_v3'
sys.path.insert(0, str(GTU / 'platform/su2'))
import criteria_v3 as criteria
import l3_line


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def baseline():
    merged = load(DATA / 'l3_v3_probe2_results.json')
    cases = DATA / Path(merged['cases']).name
    require(hashlib.sha256(cases.read_bytes()).hexdigest() == merged['cases_sha256'], 'не совпали закрепы заданий 6fe6')
    case = load(cases)
    stages = {s['id']: s for v in case['variants'] for s in v['stages']}
    return merged, stages


def line(wheel, stage, extra=None):
    rows = [dict(p, label=l3_line.point_label(p['pfrac']), verdict_v32=p['verdict']) for p in wheel['line']['line']]
    if extra is not None:
        require(all(p['pfrac'] != extra['pfrac'] for p in rows), 'точка уже есть в исходной линии')
        rows.append(extra)
    result = l3_line.line_summary(rows, stage)
    gate = l3_line.probe_pass(result, wheel['probe']['checks']['mesh_built'])
    return {'points': len(rows), 'success': result['success'], 'longest_success_run': result['longest_success_run'],
            'checks': gate['checks'], 'wheel_pass': gate['pass'], 'design': result.get('design')}


def reference():
    merged, stages = baseline()
    details = load(DATA / 'l3_v3_probe2_flags.json')
    rows = []
    for wheel, label in [('r14_j422_c2','p080'), ('r01_j131_c1','p110'), ('r25_j1018_c1','p110')]:
        previous = merged['wheels'][wheel]
        stage = stages[wheel]
        point = next(p for p in previous['line']['line'] if l3_line.point_label(p['pfrac']) == label)
        record = details['wheels'][wheel][label]
        v = record['values_end']
        require(math.isclose(point['imbalance_mean'], v['imbalance_mean'], abs_tol=0.5e-6), 'расход в сводках расходится')
        balanced = v['sign_ok'] and point['imbalance_mean'] <= criteria.CRIT_V32['imb_tol']
        residual = criteria.su2_floor(v['rho_last'], criteria.CRIT_V32) or v['drop_from_base_ref'] >= criteria.CRIT_V32['drop_min_orders']
        require(balanced == record['flags_end']['imbalance_le_tol'] and residual == record['flags_end']['residual_converged'],
                'флаги расхода или невязки расходятся с опубликованными числами')
        checked = line(previous, stage)
        require(checked['checks'] == previous['probe']['checks'] and point['verdict'] == record['verdict_v32'],
                'пересчёт линии расходится с опубликованной пробой')
        samples = sorted((int(i), drop) for i, drop in record['drop_trajectory'].items())
        rows.append(dict(wheel=wheel, label=label, verdict_v32=point['verdict'], wheel_in_kg_s=point['m_wheel'],
                         imbalance_pct=100*point['imbalance_mean'], rho_last=v['rho_last'], base_drop=v['drop_from_base_ref'],
                         base_iters=record['base_iters'], last_three_base_drop_samples=samples[-3:],
                         residual_held_from=record['first_iter']['residual_converged'],
                         balance_held_from=record['first_iter']['imbalance_le_tol'], failed=record['failed_v32'],
                         choke_margin_geometry=stage['choke']['margin'], line_v32=checked))
    return {'source': details['run_id'], 'controls_from_published_aggregates': rows}


def verify(root, spec, merged, stage):
    wheel = spec['stage']
    label = l3_line.point_label(spec['pfrac'])
    folder = root / wheel / label
    point = load(folder / 'l3_point.json')
    pack = load(folder.parent / 'l3_pack_summary.json')
    fact = load(folder / 'fact_record.json')
    sweep = load(folder / 'sweep_summary.json')
    strat_path = folder / 'strategy.json'
    require(hashlib.sha256(strat_path.read_bytes()).hexdigest() == spec['strategy_sha256'], 'чужая стратегия')
    require(pack['stage'] == wheel == point['stage'] == fact['wheel'] and point['label'] == label,
            'чужое колесо или метка')
    require(pack['pfracs'] == [spec['pfrac']] and point['pfrac'] == spec['pfrac'] and pack['np'] == spec['np']
            and fact['iter_cap'] == spec['iter_cap'], 'не совпали доля давления, число процессов или лимит итераций')
    require(all(pack[key] == merged[key] for key in ('cases_sha256','setup_sha256')), 'чужая постановка или случаи')
    mesh = pack['mesh_info']
    require(mesh['NPOIN'] == spec['mesh_nodes'] and mesh['md5'] == fact['mesh']['md5'] == spec['mesh_md5'],
            'сетка отличается от подготовленной для сравнения')
    target = spec['p_base_target_Pa']
    require(all(math.isclose(v, target, rel_tol=1e-8) for v in (point['p_out_Pa'], sweep['p_base_target'])),
            'давление расходится с исходной постановкой')
    args = stage['args']
    used_steps = [s for s in sweep['steps'] if not str(s.get('decision','')).endswith('_backoff')]
    require(all((folder / s['dir']).resolve().is_relative_to(folder.resolve()) for s in used_steps), 'папка шага вне точки')
    strategy = load(strat_path)
    numbers, _, series = criteria.run_numbers(str(folder), args['pr'], fact.get('field'), sweep, strategy, criteria.CRIT_V33)
    require(series['_dirs'] and not series['_missing'] and len(series['rho']) == sum(s['rows'] for s in used_steps),
            'истории шагов отсутствуют или число строк не совпало со сводкой')
    if numbers['base_reached']:
        base = strategy['steps'][-1]['name']
        steps = [s for s in used_steps if s['step'] == base or s['step'].startswith(base + '_')]
        require(steps and math.isclose(steps[-1]['p_out'], target, rel_tol=1e-8) and steps[-1]['frac'] == 1.0,
                'последний шаг базы не достиг заданного давления и номинальной частоты')
    v32, v33 = criteria.v32_from_numbers(numbers), criteria.v33_from_numbers(numbers)
    require(point['criteria_version'] == 'v3.2' and point['verdict_v32'] == v32['verdict']
            and point['criteria_v32'] == v32['criteria'], 'расходятся пересчитанные и записанные флаги/вердикт')
    m_in, m_out = series['m_in'][-1], series['m_out'][-1]
    count = args['z'] * (2 if args.get('double_sided') else 1)
    require(point['n_passages'] * point['sides'] == count, 'не совпало число каналов/сторон')
    pairs = [(point['m_in_passage'], m_in), (point['m_out_passage'], m_out), (point['m_wheel'], m_in * count),
             (point['imbalance_mean'], numbers['imbalance_mean']), (point['pr_tt'], numbers['pr_last']), (point['eta_tt'], numbers['eta_last'])]
    require(all(a is not None and b is not None and math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-10) for a,b in pairs),
            'расход, дисбаланс, степень повышения давления или КПД не подтверждены историями')
    require(not v32['unchecked'], 'часть флагов v3.2 не проверена: ' + ', '.join(v32['unchecked']))
    return dict(wheel=wheel, label=label, raw_history_rows=len(series['rho']), point_verified_v32=v32['verdict']=='success',
                verdict_v32=v32['verdict'], failed_v32=v32['failed'], residual_branch_v32=v32['residual_branch'],
                diagnostic_v33=v33['verdict'], residual_branch_v33=v33['residual_branch'],
                pressure_Pa=target, wheel_in_kg_s=m_in*count, wheel_out_signed_kg_s=m_out*count,
                imbalance_pct=100*numbers['imbalance_mean'], choke_margin_geometry=stage['choke']['margin'],
                line_v32=line(merged['wheels'][wheel], stage, point))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('collected', nargs='?', type=Path, help='каталог задачи su2-l3-midpoints-6fe6 после collect')
    root = parser.parse_args(argv).collected
    if root is None:
        print(json.dumps(reference(), ensure_ascii=False, indent=2, allow_nan=False))
        return 0
    merged, stages = baseline()
    result, status = [], 0
    for spec in load(HERE/'su2_midpoints_jobs.json')['input']['points']:
        try:
            record = verify(root, spec, merged, stages[spec['stage']])
            if not record['point_verified_v32']:
                status = max(status, 1)
        except (OSError, ValueError, TypeError, KeyError, IndexError, ZeroDivisionError) as err:
            record = {'wheel':spec['stage'], 'point_verified_v32':False, 'insufficient_or_inconsistent':str(err)}
            status = 2
        result.append(record)
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    return status


if __name__ == '__main__':
    sys.exit(main())
