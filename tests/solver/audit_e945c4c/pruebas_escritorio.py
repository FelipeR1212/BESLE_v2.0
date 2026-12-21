"""Pruebas de consistencia en memoria. No instala software ni altera el ZIP original."""

from escritorio import validate
from rutas import DATA
import json
import zipfile
import unittest
import tempfile
from pathlib import Path


class TestDesktop(unittest.TestCase):

    def setUp(self):
        self.src = DATA / 'datos' / '17396231505-server-rehearsal.zip'
        if not self.src.is_file():
            self.skipTest('Set BESLE_AUDIT_DIR to the extracted evidence folder')

    def test_server_only(self):
        self.assertFalse(validate(self.src, True)['prueba_interactiva_windows11'])
        with self.assertRaises(ValueError):
            validate(self.src)

    def changed(self, member, func):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / 'alterado.zip'
            with zipfile.ZipFile(self.src) as z, zipfile.ZipFile(dest, 'w') as out:
                for f in z.namelist():
                    raw = z.read(f)
                    out.writestr(f, func(raw) if f == member else raw)
            with self.assertRaises((ValueError, KeyError)):
                validate(dest, True)

    def test_wrong_profile_bytes(self):
        self.changed('mitad-profile.json', lambda a: a + b' ')

    def test_clamp(self):

        def corrupt(a):
            d = json.loads(a)
            d['cases']['P2B']['clamped'] = 0
            return json.dumps(d).encode()
        self.changed('validation.json', corrupt)

    def test_guide_is_separate(self):
        result = validate(self.src, True)
        self.assertIs(result['guia_P2'], False)
        self.assertEqual(result['huellas_vtk_P0'], 600)

    def test_inventory(self):
        self.changed('despues.csv', lambda a: a + b'\n')

    def test_missing_vtk(self):
        self.changed('mitad-vtk.csv', lambda a: b'\n'.join(a.splitlines()[:-1]))

    def test_dll(self):

        def corrupt(a):
            d = json.loads(a)
            d['original']['dlls'][1]['msmpi'] = '0' * 64
            return json.dumps(d).encode()
        self.changed('estado.json', corrupt)

    def test_other_build(self):

        def corrupt(a):
            d = json.loads(a)
            d['commit'] = '1' * 40
            return json.dumps(d).encode()
        self.changed('validation.json', corrupt)

if __name__ == '__main__':
    unittest.main()
