import importlib.util
from pathlib import Path
import tempfile
import unittest
import hashlib

spec = importlib.util.spec_from_file_location('inventory', Path(__file__).with_name('inventory.py'))
inventory = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inventory)


class FingerprintTests(unittest.TestCase):
    def test_empty_and_multiblock(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'payload'
            for data in (b'', b'QGAUGEP1' + b'x' * (9 * 1024 * 1024)):
                path.write_bytes(data)
                result = inventory.fingerprint(path)
                self.assertEqual(result['sha256'], hashlib.sha256(data).hexdigest())
                self.assertEqual(result['bytes'], len(data))
                self.assertEqual(result['magic_hex'], data[:8].hex())

    def test_mutation_changes_hash(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'payload'
            path.write_bytes(b'first')
            first = inventory.fingerprint(path)
            path.write_bytes(b'other')
            self.assertNotEqual(first['sha256'], inventory.fingerprint(path)['sha256'])


if __name__ == '__main__':
    unittest.main()
