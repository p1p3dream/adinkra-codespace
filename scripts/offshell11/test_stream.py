import io
import unittest
from pathlib import Path
from verify_map_stream import verify


class StreamTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.payload = (Path(__file__).resolve().parents[2] /
                       'docs/11d-offshell-work/P01/toy-map.off11').read_bytes()
        cls.gaussian = (Path(__file__).resolve().parents[2] /
                        'docs/11d-offshell-work/P01/toy-map-gaussian.off11').read_bytes()
        cls.merged = (Path(__file__).resolve().parents[2] /
                      'docs/11d-offshell-work/P01/toy-map-merged.off11').read_bytes()
        cls.legacy = (Path(__file__).resolve().parents[2] /
                      'docs/11d-offshell-work/P01/bf-alpha0-metric.off11').read_bytes()
        cls.legacy_fb = (Path(__file__).resolve().parents[2] /
                         'docs/11d-offshell-work/P01/fb-p0-alpha0-metric-div6.off11').read_bytes()
        cls.threeform_bf = (Path(__file__).resolve().parents[2] /
                            'docs/11d-offshell-work/P01/bf-alpha0-threeform.off11').read_bytes()
        cls.threeform_fb = (Path(__file__).resolve().parents[2] /
                            'docs/11d-offshell-work/P01/fb-p0-alpha0-threeform-div6.off11').read_bytes()
        cls.metric_product = (Path(__file__).resolve().parents[2] /
                              'docs/11d-offshell-work/P01/bf-after-fb-metric-alpha0-p0.off11').read_bytes()

    def test_independent_fixture(self):
        report = verify(io.BytesIO(self.payload))
        self.assertEqual(report['terms'], 2)
        self.assertEqual(report['degree_shift'], 1)

    def test_gaussian_fixture(self):
        report = verify(io.BytesIO(self.gaussian))
        self.assertEqual(report['field'], 'Q(i)')
        self.assertEqual(report['terms'], 2)

    def test_exact_merged_fixture(self):
        import hashlib
        import struct
        report = verify(io.BytesIO(self.merged))
        self.assertEqual(report['terms'], 1)
        name = b'literal_entries'
        body = (b'OFF11MP1' + b'a' * 64 + b'b' * 64 +
                struct.pack('<QQBBBiB', 2, 1, 0, 0, 1, 1, len(name)) +
                name + struct.pack('<Q', 1) +
                struct.pack('<QQ', 0, 0) +
                struct.pack('<11H', 1, *([0] * 10)) +
                struct.pack('<H', 5) + b'Q:3/1')
        self.assertEqual(self.merged, body + hashlib.sha256(body).digest())

    def test_legacy_bf_slice_fixture(self):
        report = verify(io.BytesIO(self.legacy))
        self.assertEqual(report['domain_dimension'], 352)
        self.assertEqual(report['codomain_dimension'], 66)
        self.assertEqual(report['terms'], 121)
        self.assertEqual(report['normalization_id'], 'internal_bf_alpha0_metric_slice_v1')

    def test_legacy_fb_slice_fixture(self):
        report = verify(io.BytesIO(self.legacy_fb))
        self.assertEqual(report['domain_dimension'], 66)
        self.assertEqual(report['codomain_dimension'], 352)
        self.assertEqual(report['degree_shift'], 1)
        self.assertEqual(report['terms'], 110)
        self.assertEqual(report['normalization_id'], 'internal_fb_p0_alpha0_metric_div6_v1')

    def test_threeform_bf_slice_fixture(self):
        report = verify(io.BytesIO(self.threeform_bf))
        self.assertEqual(report['domain_dimension'], 352)
        self.assertEqual(report['codomain_dimension'], 165)
        self.assertEqual(report['terms'], 495)
        self.assertEqual(report['normalization_id'], 'internal_bf_alpha0_threeform_slice_v1')

    def test_threeform_fb_slice_fixture(self):
        report = verify(io.BytesIO(self.threeform_fb))
        self.assertEqual(report['domain_dimension'], 165)
        self.assertEqual(report['codomain_dimension'], 352)
        self.assertEqual(report['degree_shift'], 1)
        self.assertEqual(report['terms'], 1320)
        self.assertEqual(report['normalization_id'], 'internal_fb_p0_alpha0_threeform_div6_v1')

    def test_metric_product_fixture(self):
        report = verify(io.BytesIO(self.metric_product))
        self.assertEqual(report['domain_dimension'], 66)
        self.assertEqual(report['codomain_dimension'], 66)
        self.assertEqual(report['degree_shift'], 1)
        self.assertEqual(report['parity'], 0)
        self.assertEqual(report['terms'], 76)

    def test_digest_and_semantic_mutations(self):
        bad = bytearray(self.payload)
        bad[-1] ^= 1
        with self.assertRaises(ValueError):
            verify(io.BytesIO(bad))
        bad = bytearray(self.payload)
        bad[154] = 2
        import hashlib
        bad[-32:] = hashlib.sha256(bad[:-32]).digest()
        with self.assertRaises(ValueError):
            verify(io.BytesIO(bad))


if __name__ == '__main__':
    unittest.main()
