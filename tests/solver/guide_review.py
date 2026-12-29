"""Audit the Windows installer pairs without running executables or changing acceptance.

Run python3 tests/solver/guide_review.py data manifest.json review. The manifest
maps each rank count to the guide-pair ZIP name and SHA-256 of the pinned job.
The direct experiment, prior 2.1.1 series and physical diagnostics are separate.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import json
import math
from pathlib import Path

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import SOL, comparar, exigir, huella, normalizar, norm2, salida, tabla, vtk
from check_reference_fields import p0_stiffness
from guide_pair import BUILDS, DATA, FIX, P2_FILES, RANKS, SOURCE, settings, inspect_log
from p0_kernel_pairs import opened, threshold
from p2_sampling import sample
from p2_surface_limits import inspect
from profile_matrix import record

TRIAL = '4d44395f5d8ec718a3ced575b0414f7ea527c3e6'
RUN = 52606245584
PAIRS = {
    '2': ('18181595492', '90e115361290f78325641088680b22e1862eee5b3dc23b10142817967ca5e4cb'),
    '4': ('18181316258', 'a66e5725ee737cf2deb5398489f696574901807c0722b9e5e4678e1c0e67e3bc'),
    '8': ('18182558353', '7709f252d3d75fef7aa1bfc06633144ced58506452f067a02ed9885332a1357d'),
}
ARCHIVES = {
    'earlier': dict(name='17153032615-besle-2.1.1-windows-x64.zip',
                    sha256='09d528ac78dd52a4a51d3615c60c51a0cfb21ae05b8e711a6e89378de015fd80'),
    'installed': dict(name='18119292447-besle-2.1.1-windows-x64.zip',
                      sha256='a878f6ead2a87cde1e3aec9ddae863e520d8c637a6ab9a25fffd1df4906b5a60'),
    'linux': dict(name='18119607588-solver-linux.zip',
                  sha256='b4663f0c93c068a194551ac6b28620563e7034292eca4f6cea639a32e20afdc1'),
    'previous_control': dict(name='17920797049-p2-published.zip',
                             sha256='55d974c087ef21838e7fda527d9d207f0e784efcf09e2aa22b7be95a60d55140'),
}
STEPS = {'quick': 1, 'edited': 200}
P2 = ('control', 'P2A', 'P2B')


def read_manifest(path):
    specs = json.loads(path.read_bytes())
    exigir(set(specs) == set(map(str, RANKS)), 'One ZIP per rank count')
    for n, p in specs.items():
        code, digest = PAIRS[n]
        exigir(p['name'] == f'{code}-guide-pair-{n}.zip' and p['sha256'] == digest
               and p.get('commit', TRIAL) == TRIAL and p.get('run', RUN) == RUN, 'Bad manifest entry')
    return specs


def pair_hosts(hosts):
    exigir(set(hosts) == set(BUILDS), 'Two products required')
    for k, item in hosts.items():
        hashes = tuple(item[label]['sha256'] for label in ('setup', 'binary', 'launcher'))
        exigir(hashes == BUILDS[k][2:] and item['commit'] == TRIAL and
               item['system'].startswith('Windows'), 'Product identity')
    for k in ('system', 'cpu', 'mpi', 'msmpi', 'msmpi_version'):
        exigir(hosts['published'][k] == hosts['candidate'][k], 'Unpaired hosts')
    return hosts['candidate']['cpu']


def read_trial(z, version, case, n, log_rows):
    prefix = f'{version}/{case}/'
    item = record(z, prefix+'metrics.json')
    cfg = z.read(prefix+'BESLE.nml')
    exigir(normalizar(cfg).decode('ascii') == settings(case, n) and cfg == z.read(prefix+'BESLE-used.nml')
           and huella(cfg) == item['nml'], 'Configuration drift')
    for name in DATA if case in STEPS else P2_FILES:
        path = SOURCE/name if case in STEPS else FIX/Path(name).name
        exigir(normalizar(z.read(prefix+Path(name).name)) == normalizar(path.read_bytes()), name)
    text = z.read(prefix+'BESLE.log').decode('utf-16')
    log = inspect_log(text, n, STEPS.get(case, 1))
    exigir(all(item[k] == v for k, v in log.items()), 'Log mismatch')
    loc = prefix+'Results/'
    vtks = {p[len(loc):] for p in z.namelist() if p.startswith(loc) and p.endswith('.vtk')}
    exigir(vtks == set(item['vtk']) and all(huella(z.read(loc+f)) == item['vtk'][f] for f in vtks),
           'Unaccounted VTK')
    log_rows.append(dict(ranks=n, product=version, case=case, completed=item['valid'],
                         exit=item['exit'], infog1=' '.join(sorted(set(log['infog1']))),
                         steps=log['steps'], files=len(vtks), kernels=' '.join(log['kernels']),
                         nml=huella(cfg), log=huella(z.read(prefix+'BESLE.log'))))
    if not item['valid']:
        exigir(version == 'published' and n == 8 and case in ('quick','control') and
               set(log['infog1']) == {'-13'} and item['exit'] != 0 and not vtks and
               not log['complete'], 'Unexplained failure')
        return None
    expected = ({f'Results_{i}.vtk' for i in range(1, STEPS[case]+1)}
                if case in STEPS else {'Results.vtk'})
    exigir(item['exit'] == 0 and log['complete'] and vtks == expected and
           (case != 'edited' or item['history_ok']), 'Incomplete case')
    if version == 'candidate':
        profile = record(z, loc+'numerical-profile.json')
        exigir(profile['mpi_processes'] == n and profile['profile'] == 'Standard' and
               profile['executable_sha256'].lower() == BUILDS['candidate'][3], 'Wrong Standard profile')
        if case in STEPS:
            exigir(profile['stress_recovery'] == 'balanced' and
                   profile['drm_ordered_solves'] == profile['drm_mass_solves'] == 10, 'P0 method')
        if case == 'P2B':
            exigir('Transient=0 and Quasi_static=0 -> static analysis' in text, 'No P2B notice')
    if case in P2:
        exigir(item['face'] == json.loads(json.dumps(sample(z.read(loc+'Results.vtk')))), 'Face summary')
    return z, loc


def check_saved(row, saved):
    exigir(row['status'] == saved['status'] and row['tokens'] == saved['tokens'] and
           row['files'] == saved['files'] and row['violations'] == saved['violations'] and
           not saved['structural_errors'] and
           math.isclose(row['relative_l2'], saved['relative_l2_error'], rel_tol=2.e-11, abs_tol=0.),
           'Mismatch with official comparator')


def material(fields, factor):
    """Use tensor strains and the verified Material_9 matrix in MPa."""
    exigir(factor in (.5, 1.), 'Unknown material convention')
    c = p0_stiffness().copy()
    c[:, 3:] *= factor
    s, e = fields['Sigma_ij'], fields['Epsilon_ij']
    exigir(s.shape == e.shape and s.ndim == 2 and s.shape[1] == 6, 'Unexpected tensor shape')
    return s-e@c.T


def check_material(obs, n, version, case):
    """Independent stress prediction on each product using its own stress as reference."""
    z, prefix = obs
    counts, maxima = [0, 0], [0., 0.]
    for step in range(1, STEPS[case]+1):
        name = f'Results_{step}.vtk'
        fields = vtk(z.read(prefix+name), 1440, name)
        radius = threshold(fields['Sigma_ij'])
        for j, factor in enumerate((.5, 1.)):
            residual = abs(material(fields, factor))
            counts[j] += int((residual > radius).sum())
            maxima[j] = max(maxima[j], float(residual.max()))
    return dict(ranks=n, product=version, case=case, entries=STEPS[case]*1440*6,
                half_violations=counts[0], full_violations=counts[1],
                half_max_mpa=maxima[0], full_max_mpa=maxima[1])


def read_results(label, a, b, count, tables, saved=None):
    """Accumulate unrounded per-step squared norms before division."""
    is_face = label['case'] in P2
    size = 576 if is_face else 1440
    errors, norms, over, identical = [], [], [], 0
    fields = {k: [0., 0., 0, 0.] for k in ('POINTS', *SOL)}
    for step in range(1, count+1):
        name = 'Results.vtk' if is_face else f'Results_{step}.vtk'
        raw = [z.read(prefix+name) for z, prefix in (a, b)]
        identical += int(raw[0] == raw[1])
        left, right = [vtk(v, size, name) for v in raw]
        c = comparar(left, right)
        exigir(c['total'] == (11919 if is_face else 29775), 'Numeric token count')
        errors.append(c['suma_error2'])
        norms.append(c['suma_ref2'])
        over.append(c['excesos'])
        tables['steps'].append(dict(**label, step=step, relative_l2=c['L2'], violations=c['excesos'],
                                    reference=huella(raw[0]), candidate=huella(raw[1])))
        accounted = 0
        for k, v in fields.items():
            v[0] += norm2(left[k]-right[k])
            v[1] += norm2(left[k])
            v[2] += sum(c['campos'][k]['excesos'])
            v[3] = max(v[3], c['campos'][k]['max_abs'])
            accounted += sum(c['campos'][k]['excesos'])
        exigir(accounted == c['excesos'], 'Unaccounted field errors')
    ratio = math.sqrt(math.fsum(errors)/math.fsum(norms))
    result = dict(**label, files=count, tokens=c['total']*count, identical_files=identical,
                  steps_with_excess=sum(x > 0 for x in over), violations=sum(over),
                  relative_l2=ratio, l2_pass=ratio <= TOLERANCE['max_relative_l2'])
    result['status'] = 'passed' if result['l2_pass'] and not sum(over) else 'failed'
    if saved is not None:
        check_saved(result, saved)
    tables['pairs'].append(result)
    for field, (d, ref, total, maximum) in fields.items():
        tables['fields'].append(dict(**label, field=field,
                                    relative_l2=math.sqrt(d/ref) if ref else None,
                                    violations=total, max_abs=maximum))
    return result


def add_face(tables, n, source, case, raw):
    a = inspect(raw)
    b = sample(raw)
    for target in ('within_tolerance', 'rounds_to_target'):
        t = a.pop(target)
        tables['areas'].append(dict(ranks=n, source=source, case=case, criterion=target,
                                    sha256=a['sha256'], **t))
    tables['faces'].append(dict(ranks=n, source=source, case=case, **a,
                                clamp_max_m=b['clamp_max_m'], guide=b['historical_mean']['status'],
                                area=b['area']['status']))


def planes(left, right):
    """Compare displacement components on matching undeformed x planes."""
    a, b = left['Disp'], right['Disp']
    x, y = left['POINTS']-a, right['POINTS']-b
    exigir(a.shape == b.shape == x.shape == y.shape == (576, 3) and
           np.max(abs(x-y)) < 1.e-15, 'Unpaired P2 rows')
    rows = []
    for i, count in enumerate((144, 96, 96, 96, 144)):
        mask = abs(x[:, 0]-i/400) < 1.e-15
        exigir(mask.sum() == count, 'Unexpected P2 plane')
        d = abs(a[mask]-b[mask])
        bad = d > threshold(a[mask])
        rows.append(dict(x_mm=2.5*i, rows=count, violations=int(bad.sum()),
                         rows_with_excess=int(np.any(bad, axis=1).sum()),
                         left_max_component_um=float(abs(a[mask]).max()*1.e6),
                         right_max_component_um=float(abs(b[mask]).max()*1.e6),
                         max_difference_um=float(d.max()*1.e6)))
    return rows


def rank_inputs(z, n, rows):
    summary = record(z, 'summary.json')
    exigir(summary['ranks'] == n and int(summary['run']) == RUN and
           summary['tolerances'] == TOLERANCE and summary['numerical_acceptance'] is False, 'Trial identity')
    cpu = pair_hosts(record(z, 'hosts.json'))
    values, expected = {}, set()
    for version in BUILDS:
        for case in ('control', *STEPS, *(('P2A', 'P2B') if version == 'candidate' else ())):
            key = version+'/'+case
            if key not in summary['valid']:
                exigir(case == 'edited' and not summary['valid'][version+'/quick'] and
                       not any(p.startswith(key+'/') for p in z.namelist()), 'Missing attempt')
                continue
            expected.add(key)
            obs = read_trial(z, version, case, n, rows)
            exigir(bool(obs) == summary['valid'][key], 'Run status')
            if obs:
                values[version, case] = obs
    exigir(expected == set(summary['valid']), 'Unexpected run')
    return summary, cpu, values


def check_rank(z, n, tables, reference):
    summary, cpu, values = rank_inputs(z, n, tables['runs'])
    for (version, case), obs in values.items():
        if case in P2:
            add_face(tables, n, version, case, z.read(obs[1]+'Results.vtk'))
        else:
            tables['material'].append(check_material(obs, n, version, case))
    comparisons = set()
    for case in (*STEPS, 'control'):
        if not all((k, case) in values for k in BUILDS):
            continue
        comparisons.add(case)
        read_results(dict(ranks=n, pair='published-candidate', case=case),
                     values['published', case], values['candidate', case],
                     STEPS.get(case, 1), tables, summary['comparisons'][case])
    exigir(comparisons == set(summary['comparisons']), 'Unexpected comparison')
    for pair, first, second in (
            ('published-candidate', ('published', 'control'), ('candidate', 'control')),
            ('control-static', ('candidate', 'control'), ('candidate', 'P2A'))):
        if first not in values or second not in values:
            continue
        a, b = values[first], values[second]
        if pair == 'control-static':
            read_results(dict(ranks=n, pair=pair, case='P2A'), a, b, 1, tables)
        fields = [vtk(archive.read(path+'Results.vtk'), 576, 'Results.vtk')
                  for archive, path in (a, b)]
        rows = planes(*fields)
        bad = next(r['violations'] for r in tables['fields']
                   if r['pair'] == pair and r['ranks'] == n and r['case'] in P2 and r['field'] == 'Disp')
        exigir(sum(r['violations'] for r in rows) == bad, 'Plane count differs from VTK comparison')
        tables['planes'].extend(dict(ranks=n, pair=pair, **r) for r in rows)
    for case in ('P2A', 'P2B'):
        if ('candidate', case) in values:
            raw = f'packaging-tests/reference/n{n}/{case}/Results/'
            read_results(dict(ranks=n, pair='installed-candidate', case=case),
                         (reference['installed'], raw), values['candidate', case], 1, tables)
    if ('candidate', 'P2A') in values and ('candidate', 'P2B') in values:
        read_results(dict(ranks=n, pair='candidate-A-B', case='P2B'),
                     values['candidate', 'P2A'], values['candidate', 'P2B'], 1, tables)
    return dict(cpu=cpu, outcomes=summary['valid'], compared=sorted(comparisons)), values


def prior_faces(prior, tables):
    for n in RANKS:
        for c in ('P2A', 'P2B'):
            add_face(tables, n, 'installed', c,
                     prior['installed'].read(f'packaging-tests/reference/n{n}/{c}/Results/Results.vtk'))
            if n == 4:
                add_face(tables, n, 'linux', c, prior['linux'].read(f'reference/n4/{c}/Results/Results.vtk'))
        if n != 8:
            add_face(tables, n, 'previous_control', 'control',
                     prior['previous_control'].read(f'p2-old-control-{n}/Results/Results.vtk'))


def archive_pairs(prior, runs, tables):
    for case, sub in [('quick', 'installed-results/'), ('edited', 'runtime-edit/modified-results/')]:
        a, b = [(prior[k], 'packaging-tests/'+sub) for k in ('earlier', 'installed')]
        read_results(dict(ranks=2, pair='earlier-installed', case=case), a, b, STEPS[case], tables)
        for side, ref, k in [('published', a, 'earlier'), ('candidate', b, 'installed')]:
            if (side, case) in runs:
                read_results(dict(ranks=2, pair=k+'-'+side, case=case), ref,
                             runs[side, case], STEPS[case], tables)


def run(data, manifest, out):
    specs = read_manifest(manifest)
    out.mkdir(parents=True, exist_ok=False)
    tables = {k: [] for k in ('runs', 'pairs', 'steps', 'fields', 'faces', 'areas', 'planes', 'material')}
    jobs = {}
    with ExitStack() as stack:
        prior = {k: opened(stack, data, v) for k, v in ARCHIVES.items()}
        prior_faces(prior, tables)
        observations = {}
        for n in RANKS:
            print('Reviewing', n, flush=True)
            jobs[n], observations[n] = check_rank(opened(stack, data, specs[str(n)]), n, tables, prior)
        archive_pairs(prior, observations[2], tables)
        for previous, n in ((2, 4), (2, 8), (4, 8)):
            for product in BUILDS:
                for case in STEPS:
                    if all((product, case) in observations[i] for i in (previous, n)):
                        read_results(dict(ranks=n, pair=product+f'-from-{previous}', case=case),
                                     observations[previous][product, case], observations[n][product, case],
                                     STEPS[case], tables)
    for name, rows in tables.items():
        tabla(out/(name+'.csv'), rows)
    salida(out/'summary.json', dict(jobs=jobs, sources={**ARCHIVES, **specs},
           diagnostic_only=True, trial=TRIAL, run=RUN, counts={k: len(v) for k, v in tables.items()}))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    for arg in ('data', 'manifest', 'out'):
        parser.add_argument(arg, type=Path)
    run(**vars(parser.parse_args()))
