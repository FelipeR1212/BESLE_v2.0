"""Reconcile the c2db755 HTML with the Windows output in run 52440874836.

Only the OS field of each gzip header is changed in memory, never on disk.
Accept the original browser artifact or the subset of five unchanged JSON files.
"""
from argparse import ArgumentParser
from base64 import b64decode, b64encode
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from audit_e945c4c.lectura import fichero, salida
from desktop_browser import EXPECTED, HTML, MARKER, inspect_page, validate_download
from desktop_evidence import check, digest

BROWSER = '18109769606-browser-evidence.zip'
BROWSER_SHA = 'd6bbbf288a9dc38f1c2d146633f5c34f04b5e6ce882541776b42209ae431126b'
JSON_ONLY = '18109769606-browser-json.zip'
JSON_SHA = '04f1f67ff554388ca40288cc14d3b2f51a44342a75d5af0005d01ec99e943d7b'
RUN = 52440874836


def nt_header(block):
    check(block[:10] == bytes.fromhex('1f8b0800000000000003'), 'Unexpected source gzip header')
    other = block[:9] + b'\x0a' + block[10:]
    check(gzip.decompress(block) == gzip.decompress(other), 'Numeric bytes differ')
    return other


def windows_hash(raw):
    check(digest(raw) == HTML, 'Use the HTML in the original c2db755 test package')
    before, marker, rest = raw.partition(MARKER)
    payload, end, after = rest.partition(b'</script>')
    data = json.loads(payload)

    def encoded():
        return json.dumps(data, ensure_ascii=True, separators=(',', ':')).encode()

    check(encoded() == payload, 'Original JSON encoding differs')
    blocks = sum(data['series'].values(), []) + list(data['controls'].values())
    check(len(blocks) == 604, 'Reference count')
    for block in blocks:
        blob = b64decode(block['data'], validate=True)
        block['data'] = b64encode(nt_header(blob)).decode('ascii')
    return digest(before + marker + encoded() + end + after)


def run(data, html):
    complete = (data/BROWSER).is_file()
    path = data/(BROWSER if complete else JSON_ONLY)
    check(fichero(path) == (BROWSER_SHA if complete else JSON_SHA), 'Unexpected browser job artifact')
    original = inspect_page(html)
    result = dict(run=RUN, original=original, windows_sha256=windows_hash(html.read_bytes()),
                  gzip_os_from=3, gzip_os_to=10, results={})
    with ZipFile(path) as z, TemporaryDirectory() as folder:
        check(len(z.namelist()) == len(set(z.namelist())) and z.testzip() is None, 'Corrupt evidence')
        summary = z.read('summary.json')
        check(digest(summary) == 'b8e7e47d04dccbb44721eb493ede391b6a9cd01a6dc775680371888948555d94',
              'Unexpected browser summary')
        record = json.loads(summary)
        reader = record['reader']
        check(not record['failures'] and result['windows_sha256'] == reader['html_sha256'] and
              all(reader[k] == original[k] for k in ('shell_sha256','index_sha256','blocks')),
              'Could not account for all HTML differences')
        keys = {channel+'-'+src:src for channel in ('chrome','msedge') for src in EXPECTED}
        check(record['runs'].keys() == keys.keys(), 'Incomplete browser record')
        for key, source in keys.items():
            trial = record['runs'][key]
            check(trial['source'] == source and trial['offline'] and not trial['network_requests']
                  and not trial['errors'] and trial['folder_selections'] == 4 and trial['downloads'] == 1
                  and trial['rejections'] == ['wrong_root', 'changed_P2A', 'wrong_root_after_save'],
                  'Unexpected browser trial')
            dest = Path(folder)/(key+'.json')
            dest.write_bytes(z.read(key+'/Comparacion_BESLE.json'))
            proof = validate_download(data, source, dest)
            check(proof == trial['output'], 'Download not linked to server evidence')
            result['results'][key] = proof
    return result


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('html', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    salida(args.output, run(args.data, args.html))
