"""Measure full Windows kernel switches at fixed binary, libraries and input.

The only acceptance comparison in this study is the untouched archive
against the installed 200-step series. All other pairs are diagnostics.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, exigir, fichero, huella, salida, tabla, vtk
from desktop_review import ARTIFACTS
from p0_dispatch import BUILDS, kernels
from p0_dispatch_check import NAMES, SINGLE, package, trials, vertex_rows
from p0_crosscheck import FACTORS
from p0_precision import geometry

PINS = json.loads(Path(__file__).with_name('p0-kernel-trials.json').read_bytes())


def opened(stack, data, spec):
    path = data/spec['name']
    exigir(fichero(path) == spec['sha256'], 'Archive digest '+path.name)
    z = stack.enter_context(ZipFile(path))
    exigir(len(z.namelist()) == len(set(z.namelist())), 'Duplicate ZIP entry')
    return z


def endpoints(stack, data):
    series = {}
    for key in ('archive', 'candidate'):
        spec = ARTIFACTS[key]
        meta, series[key], cfg = package(opened(stack, data, spec), key == 'archive')
        exigir(meta['commit'] == spec['commit'], 'Revision '+key)
        if key == 'archive':
            original = cfg
    exigir(original == cfg, 'Different P0 load files')
    return series, cfg


def read_step(series, name, cache):
    z, prefix, hashes = series
    raw = z.read(prefix+name)
    digest = huella(raw)
    exigir(hashes is None or hashes[name] == digest, 'Wrong VTK '+prefix+name)
    if digest not in cache:
        cache[digest] = vtk(raw, 1440, name)
    return cache[digest], digest


def stress_positions(a, b, n):
    exigir(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), 'Stress field')
    mask = abs(b-a) > threshold(a)
    return {(n, int(r)+1, int(c)+1) for r, c in np.argwhere(mask)}


def overlap(reference, observed):
    return dict(shared=len(reference & observed), absent=len(reference-observed),
                additional=len(observed-reference))


def threshold(x):
    return TOLERANCE['atol'] + TOLERANCE['rtol']*abs(x)


def distinct(positions, ids):
    return {(step, int(ids[row-1])+1, component) for step, row, component in positions}


def contributions(reference, candidate, values):
    """Exact signed field increments with both orders of each two-factor comparison."""
    v = {k: Fraction(x) for k, x in values.items()}
    v['archive'], v['candidate'] = Fraction(reference), Fraction(candidate)
    radius = Fraction(threshold(reference))

    def change(a, b):
        return (v[b] - v[a])/radius

    terms = dict(archive_to_history=change('archive', 'past-fast'),
                 source_fast=change('past-fast', 'current-fast'),
                 arithmetic_current=change('current-fast', 'current-strict'),
                 recovery_inverse_mass=change('current-strict', 'balanced-inverse'),
                 mass_balanced_recovery=change('balanced-inverse', 'standard'),
                 standard_to_candidate=change('standard', 'candidate'))
    total = change('archive', 'candidate')
    exigir(sum(terms.values()) == total, 'Archived endpoints')
    terms.update(arithmetic_past=change('past-fast', 'past-strict'),
                 source_strict=change('past-strict', 'current-strict'),
                 mass_legacy_recovery=change('current-strict', 'legacy-ordered'),
                 recovery_ordered_mass=change('legacy-ordered', 'standard'))
    exigir(terms['source_fast'] + terms['arithmetic_current'] ==
           terms['arithmetic_past'] + terms['source_strict'] and
           terms['recovery_inverse_mass'] + terms['mass_balanced_recovery'] ==
           terms['mass_legacy_recovery'] + terms['recovery_ordered_mass'], 'Alternate paths')
    terms.update(total=total, interaction_source=terms['source_strict']-terms['source_fast'],
                 interaction_recovery=terms['recovery_ordered_mass']-terms['recovery_inverse_mass'])
    return {k: float(x) for k, x in terms.items()}


def compute(data, output):
    output.mkdir(parents=True, exist_ok=False)
    with ExitStack() as stack:
        series, cfg = endpoints(stack, data)
        hosts, pairs = {}, [('official', 'archive', 'candidate')]
        for tag, spec in PINS['histories'].items():
            z = opened(stack, data, spec)
            selected = {}
            meta = trials(z, tag, cfg, spec['commit'], selected)
            native = meta['kernel']
            requests = kernels(native)
            exigir(len(requests) == 2 and requests[-1] == 'Sandybridge', 'Unpaired series')
            hosts[tag] = dict(cpu=meta['host']['cpu'].strip(), native=native, requested=requests,
                              binaries=meta['binaries'], modules=meta['modules'])
            auto = tag+'/auto/'
            for build in FACTORS:
                series[auto+build] = selected[tag+'/'+build]
            for left, right, label in SINGLE:
                if label != 'source fast':
                    pairs.append((label, auto+left, auto+right))
            pairs.extend([('arithmetic_past', auto+'past-fast', auto+'past-strict'),
                          ('balanced_endpoint', 'candidate', auto+'balanced-inverse')])
            for mode in ('auto', *requests):
                root = tag+'/'+mode+'/'
                if mode != 'auto':
                    kind = 'repeat' if mode == native else 'switch'
                    for build in BUILDS:
                        series[root+build] = selected[root+build]
                        pairs.append((kind, auto+build, root+build))
                pairs.extend([('same_setting', root+'past-fast', root+'standard'),
                              ('source_control', root+'past-fast', root+'current-fast'),
                              ('old_endpoint', 'archive', root+'past-fast'),
                              ('new_endpoint', 'candidate', root+'standard')])
        xyz, ids, _ = geometry()
        details, sites, contrasts, paths = [], [], [], []
        exigir(len({p[1:] for p in pairs}) == len(pairs), 'Duplicate pairs')
        positions = {p:set() for p in pairs}
        totals = {p:Counter() for p in pairs}
        for step, name in enumerate(NAMES, 1):
            cache = {}
            fields = {key:read_step(src, name, cache) for key, src in series.items()}
            for v in cache.values():
                exigir(np.max(abs(v['POINTS']-v['Disp']-xyz)) < 1.e-15, 'Wrong mesh')
            for p in pairs:
                kind, left, right = p
                (a, ha), (b, hb) = fields[left], fields[right]
                comp = comparar(a, b)
                bad = stress_positions(a['Sigma_ij'], b['Sigma_ij'], step)
                exigir(len(bad) == comp['excesos'] and comp['total'] == 29775, 'Non-stress difference')
                positions[p].update(bad)
                totals[p].update(identical=int(ha == hb), passes=int(comp['pasa']),
                                 num=comp['suma_error2'], den=comp['suma_ref2'])
                if not comp['pasa']:
                    details.append(dict(kind=kind, left=left, right=right, step=step,
                                        excess=len(bad), l2=comp['L2'], locations=sorted(bad)))
            for v in vertex_rows(fields['archive'][0], fields['candidate'][0], ids, xyz):
                exigir(v['field'] == 'Sigma_ij', 'Non-stress exception')
                sites.append(dict(step=step, **v))
                rows = np.array(v['rows'])-1

                def value(key):
                    values = fields[key][0]['Sigma_ij'][rows, v['component']-1]
                    exigir(np.all(values == values[0]), 'Inconsistent repeated vertex')
                    return float(values[0])

                radius = threshold(v['reference'])
                for tag in hosts:
                    values = {k:value(tag+'/auto/'+k) for k in FACTORS}
                    paths.append(dict(host=tag, step=step, region=v['region'], vertex=v['vertex_id'],
                        tensor=v['tensor'], count=len(rows), limit_MPa=radius,
                        **contributions(v['reference'], v['candidate'], values)))
                    old, now, old_fixed, now_fixed = [value(tag+'/'+choice+'/'+case)
                        for choice in ('auto', 'Sandybridge') for case in ('past-fast', 'standard')]
                    contrasts.append(dict(host=tag, step=step, region=v['region'], vertex=v['vertex_id'],
                        tensor=v['tensor'], count=len(rows), limit_MPa=radius,
                        archive_MPa=v['reference'], installed_MPa=v['candidate'],
                        old_auto_MPa=old, old_fixed_MPa=old_fixed, standard_auto_MPa=now,
                        standard_fixed_MPa=now_fixed, old_switch_radii=(old_fixed-old)/radius,
                        standard_switch_radii=(now_fixed-now)/radius,
                        native_gap_radii=(now-old)/radius, fixed_gap_radii=(now_fixed-old_fixed)/radius))
            if step%50 == 0:
                print('Windows step', step, flush=True)
    gate = positions[pairs[0]]
    grouped = {(v['step'], row, v['component']) for v in sites for row in v['rows']}
    exigir(gate == grouped and len(gate) == 68 and len(sites) == 13 and
           len(distinct(gate, ids)) == 13, 'Historical scope')
    summary = []
    for p in pairs:
        kind, left, right = p
        t = totals[p]
        rel = math.sqrt(t['num']/t['den'])
        # acceptance.py applies the norm limit to the entire series.
        ok = not positions[p] and rel <= TOLERANCE['max_relative_l2']
        summary.append(dict(kind=kind, left=left, right=right, passed=ok, steps_passing=t['passes'],
                            identical_steps=t['identical'], excess=len(positions[p]), relative_l2=rel,
                            sites=len(distinct(positions[p], ids)), **overlap(gate, positions[p])))
    counts = Counter(official=1, repeat=3, switch=15, source_control=9, old_endpoint=9,
                     new_endpoint=9, same_setting=9, arithmetic_past=3, balanced_endpoint=3)
    counts.update({kind:3 for _, _, kind in SINGLE if kind != 'source fast'})
    exigir(Counter(row['kind'] for row in summary) == counts, 'Pair coverage')
    tabla(output/'paths.csv', paths)
    tabla(output/'pairs.csv', summary)
    tabla(output/'contrasts.csv', contrasts)
    salida(output/'sites.json', sites)
    salida(output/'failed_steps.json', details)
    salida(output/'native.json', dict(hosts=hosts, gate=summary[0], tolerances=TOLERANCE,
        sources=PINS['histories'], endpoints={k:ARTIFACTS[k] for k in ('archive', 'candidate')}))
    return summary


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('output', type=Path)
    result = compute(**vars(p.parse_args()))
    print('Archive comparison', result[0])
    raise SystemExit(int(not result[0]['passed']))
