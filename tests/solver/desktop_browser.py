"""Exercise the offline c2db755 review page with actual browser file inputs and downloads.

Only archived server rehearsals are valid fixtures. No evidence from a client
computer is accepted here. No application or installer is executed.
"""
from argparse import ArgumentParser
from base64 import b64decode
from gzip import decompress
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
import traceback

from desktop_evidence import check, digest
from desktop_pair import run as bind_pair
from desktop_rehearsal import stage
from desktop_review import ARTIFACTS, references, render

# From the released test ZIP and the two independent Node/Python checks at c2db755.
HTML = 'f8ef0d8e862f7a8493f0d6b8765bf83c3d2ed76e167362a6a5948f58eeaaa80e'
SHELL = '850f2de0931839fa3407e582bad2c85f28ded810858f0b2f153eda3477100e6f'
FIELD_INDEX = '87e956f288eb7cbf38807463f07c0f642d6977af4a69091bd84ac903848c5b3a'
EXPECTED = {
    'server1': '8b155e5de4893533adabb8d11a02606d3ae5ba43a9765d85a8bd45d0dffc1f55',
    'server2': 'd03fa1b52e56f716ff92e8788be81cdf9e4f72ec07c14c37129256cc7c651b92',
}
MARKER = b'<script type="application/json" id="reference">'


def inspect_page(path):
    """Check all display and program bytes, then every decompressed numeric block.

    Python gzip implementations differ across platforms. Always record whether
    the complete file is byte-identical as a separate observation.
    """
    raw = path.read_bytes()
    before, tag, rest = raw.partition(MARKER)
    payload, end, after = rest.partition(b'</script>')
    shell = digest(before + tag + b'__BESLE_DATA__' + end + after)
    check(tag and end and shell == SHELL, 'Unexpected template or JavaScript')
    meta = json.loads(payload)
    blocks = [v for series in meta['series'].values() for v in series] + list(meta['controls'].values())
    check(len(blocks) == 604, 'Unexpected reference count')
    for item in blocks:
        data = decompress(b64decode(item.pop('data'), validate=True))
        check(digest(data) == item['sha'], 'Corrupt numeric block')
    index = digest(json.dumps(meta, sort_keys=True, separators=(',', ':')).encode())
    check(index == FIELD_INDEX, 'References or settings changed')
    return dict(html_sha256=digest(raw), exact_package_html=digest(raw) == HTML,
                shell_sha256=shell, index_sha256=index, blocks=len(blocks))


def validate_download(data, source, path):
    paired = bind_pair(data/ARTIFACTS[source]['name'], path, hosted=True)
    check(paired['consistent'] and not paired['desktop'] and not paired['full_gate_evaluated']
          and paired['local_reference'] == 'passed'
          and paired['historical_p0'] == paired['historical_p2'] == 'failed', 'Unexpected scope or decision')
    actual = digest(path.read_bytes())
    check(actual == EXPECTED[source], 'Browser output differs from the Node/Python baseline')
    return dict(sha256=actual, **paired)


def choose(page, button, directory):
    with page.expect_file_chooser() as selected:
        page.locator(button).click()
    chooser = selected.value
    check(chooser.is_multiple() and chooser.element.get_attribute('webkitdirectory') is not None,
          'Not a directory file input')
    chooser.set_files(str(directory.resolve()), timeout=60000)
    # Wait for the old view to be replaced, also when a rejection is almost instantaneous.
    page.locator('#failure:visible, #results:visible').first.wait_for(timeout=180000)
    page.locator('#folder:enabled').wait_for(state='attached')


def reject(page, button, directory, message):
    choose(page, button, directory)
    check(page.locator('#failure').is_visible() and message in page.locator('#failure').inner_text()
          and not page.locator('#save').is_visible() and page.locator('#open').is_visible(),
          'Expected a recoverable validation error and no stale download')


def layout(page, width):
    page.set_viewport_size(dict(width=width, height=880))
    check(page.evaluate('document.documentElement.scrollWidth <= document.documentElement.clientWidth'),
          'Page overflows at ' + str(width))
    for name in ('open', 'save', 'again'):
        item = page.locator('#' + name)
        if item.is_visible():
            rect = item.bounding_box()
            check(rect and rect['x'] >= 0 and rect['x']+rect['width'] <= width, 'Clipped button')


def exercise(browser, html, data, source, root, paths, output):
    network, errors, downloads = [], [], []
    context = browser.new_context(offline=True, accept_downloads=True, locale='es-CO',
                                  viewport={'width':1366, 'height':880})
    try:
        context.on('request', lambda request: network.append(request.resource_type)
                   if not request.url.startswith(('file:', 'blob:', 'data:')) else None)
        page = context.new_page()
        page.on('pageerror', lambda error: errors.append(str(error)))
        page.on('download', lambda item: downloads.append(item.suggested_filename))
        page.goto(html.resolve().as_uri(), timeout=90000)
        page.locator('#open').wait_for()
        for width in (390, 1366):
            layout(page, width)
        page.screenshot(path=output/'start.png', full_page=True)
        reject(page, '#open', root/'Evidencias', 'carpeta completa')
        # Modify a temporary copy only. Keep its size so the content check must detect it.
        short = paths['P2A']/'Results.vtk'
        original = short.read_bytes()
        try:
            short.write_bytes(bytes([original[0] ^ 1]) + original[1:])
            reject(page, '#open', root, 'cambió')
        finally:
            short.write_bytes(original)
        choose(page, '#open', root)
        if page.locator('#failure').is_visible():
            raise ValueError(page.locator('#failure').inner_text())
        check(page.locator('#summary').inner_text() == '604 archivos VTK verificados'
              and 'No acredita Windows 11' in page.locator('#scope').inner_text()
              and 'P0 y P2' in page.locator('#verdict').inner_text()
              and '1, 13, 78, 79, 172' in page.locator('#detail').inner_text()
              and page.locator('[role=progressbar]').get_attribute('aria-valuenow') == '604',
              'Incorrect visible summary')
        rows = page.locator('#comparisons tr')
        faces = page.locator('#samples tr')
        check(rows.count() == 10 and rows.locator('.ok').count() == 9
              and rows.locator('.warn').count() == 1 and rows.last.locator('td').nth(2).inner_text() == '68',
              'Comparison table does not match the rehearsal')
        check(faces.count() == 2 and faces.locator('.ok').count() == faces.locator('.warn').count() == 2,
              'P2 table status')
        for r in faces.all():
            cells = r.locator('td').all_inner_texts()
            check(cells[1:] == ['4,854815', 'Fuera del límite', '4,847861', 'Cumple', '4,925610'],
                  'P2 sample, area mean or peak conflated')
        for width in (390, 1366):
            layout(page, width)
            page.screenshot(path=output/f'results-{width}.png', full_page=True)
        with page.expect_download(timeout=30000) as saving:
            page.locator('#save').click()
        dest = output/'Comparacion_BESLE.json'
        saving.value.save_as(dest)
        pair = validate_download(data, source, dest)
        reject(page, '#again', root/'Evidencias', 'carpeta completa')
        check(downloads == [dest.name] and not network and not errors,
              ('Unexpected downloads, requests or JavaScript exceptions', downloads, network, errors))
        return dict(browser_version=browser.version, source=source, output=pair, offline=True,
                    network_requests=len(network), errors=len(errors), downloads=len(downloads),
                    folder_selections=4, rejections=['wrong_root', 'changed_P2A', 'wrong_root_after_save'],
                    viewport_widths=[390, 1366])
    finally:
        context.close()


def run(data, output, html=None, channels=('chrome', 'msedge')):
    from playwright.sync_api import sync_playwright

    output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as folder, sync_playwright() as api:
        temp = Path(folder)
        if html is None:
            html = temp/'VERIFICAR_BESLE.html'
            render(references(data), html)
        info = inspect_page(html)
        results = dict(os=platform.platform(), reader=info, runs={}, failures=[])
        print(info, flush=True)
        for source in EXPECTED:
            root = temp/source/'Prueba BESLE con espacios y acentos áé'
            paths = stage(data, root, source)
            for channel in channels:
                key = channel+'-'+source
                dest = output/key
                dest.mkdir()
                print('Running', key, flush=True)
                try:
                    browser = api.chromium.launch(channel=channel, headless=True)
                    try:
                        results['runs'][key] = exercise(browser, html, data, source, root, paths, dest)
                    finally:
                        browser.close()
                except Exception:
                    traceback.print_exc()
                    results['failures'].append(key)
                (output/'summary.json').write_text(json.dumps(results, indent=2)+'\n', encoding='utf8')
        check(not results['failures'] and len(results['runs']) == len(channels)*2, 'Incomplete browser checks')
        print('Browser rehearsals passed. No Windows 11 client validation.', flush=True)


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--html', type=Path, help='Use the original verifier instead of rebuilding it')
    p.add_argument('--channels', nargs='+', choices=['chrome', 'msedge'], default=['chrome', 'msedge'])
    run(**vars(p.parse_args()))
