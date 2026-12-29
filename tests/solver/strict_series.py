"""Collect paired 200-step P0 runs on disposable GitHub-hosted workers.

Build the old 3342582 solver under strict arithmetic. Compare it with the
installed Windows 2.1.1 executable, or a current Linux Release build. Keep
all direct failures, including those after the first step. The original
solver workflow and its strict migration decision remain independent.
"""
import os
from pathlib import Path
import shutil
import subprocess

from check_profiles import check
from phase4 import WIN, mpi, monitor
from runtime_inventory import inventory
from strict_project import CASES, OLD, ROOT, digest, execute, migrate, require, write

BUILD = '4d44395f5d8ec718a3ced575b0414f7ea527c3e6'
SETUP = 'b415b3c3c524fd62a6a6dd2d1dbdbb3566f25e9b7e3968d687da2b5886d0047d'
ENGINE = 'cec98ea244beae76f01e482b180179c4c2e15b39db1da58274e0db5d5db9b1f1'
OUT = ROOT/'validation/strict-series'


def observe(cmd, folder, env, binary):
    if WIN and binary.parent.name == 'bin':
        env['PATH'] = os.environ['LAB_UCRT']+os.pathsep+env['PATH']
    info = monitor(cmd, folder, env, folder, binary, 1200)
    require(info['exit'] == 0 and len(info['rank_modules']) == 2, 'Incomplete run or module trace')


def installed():
    setup = ROOT/'package/dist/BESLE-2.1.1-Windows-x64-Setup.exe'
    folder = Path(os.environ['ProgramFiles'])/'BESLE/2.1.1'
    require(not folder.exists() and digest(setup) == SETUP, 'Package or runner mismatch')
    subprocess.run([setup, '/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART'], check=True, timeout=240)
    exe = folder/'BESLE.exe'
    require(digest(exe) == ENGINE and BUILD in (folder/'VERSION').read_text(), 'Installed version')
    return exe


def main():
    require(os.getenv('HOST_KIND') == 'github-hosted' and os.getenv('GITHUB_ACTIONS') == 'true'
            and os.getenv('GITHUB_REPOSITORY') == 'FelipeR1212/BESLE_v2.0'
            and os.getenv('GITHUB_REF') == 'refs/heads/feature/windows-2.1.1', 'Hosted development job only')
    rev = subprocess.check_output(['git','-C','reference-phase2','rev-parse','HEAD'], text=True).strip()
    require(rev == OLD, 'Reference checkout')
    OUT.mkdir(parents=True, exist_ok=False)
    prior = ROOT/'build-phase2-strict'
    check(prior, 'baseline-strict', 20)
    shutil.copyfile(prior/'compile_commands.json', OUT/'before.json')
    previous = prior/'bin'/('BESLE.exe' if WIN else 'BESLE')
    if WIN:
        solver = installed()
    else:
        solver = ROOT/'build/bin/BESLE'
        check(ROOT/'build', 'strict', 22)
        shutil.copyfile(ROOT/'build/compile_commands.json', OUT/'after.json')
    host = inventory(solver, WIN)
    host.update(source=OLD, previous=digest(previous), installed_build=BUILD if WIN else None,
                run=os.environ['GITHUB_RUN_ID'], steps=200)
    write(OUT/'host.json', host)
    results = {}
    for case in CASES:
        reference = OUT/case/'reference'
        execute(reference, previous, mpi, case, 'reference', 200, observe)
        report = migrate(reference, OUT/case/'migration', solver, mpi, case, 200, observe)
        require(host['previous'] == digest(previous) and report['solver'] == host['binary']['sha256'],
                'Executable changed')
        results[case] = report['checks']
        write(OUT/'checks.json', results)
    # This additional job tests replay fidelity. Report both decisions in the
    # job summary. The existing strict gate still evaluates raw defaults.
    with Path(os.environ['GITHUB_STEP_SUMMARY']).open('a', encoding='utf8') as stream:
        print('|Case|Archive replay|Normal migration|Normal excesses|', file=stream)
        print('|---|---|---|---|', file=stream)
        for case, pair in results.items():
            print('|',case,'|',pair['replay']['status'],'|',pair['current']['status'],'|',
                  pair['current']['violations'],'|',file=stream)
    require(all(r['replay']['status'] == 'passed' for r in results.values()), 'Archive replay differs')


if __name__ == '__main__':
    main()
