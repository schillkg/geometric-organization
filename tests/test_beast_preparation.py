"""Regression checks for BEAST routing, supplied masks and mask validation."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import shared


class BeastPreparation(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.shape = (3, 4, 5)
        self.affine = np.diag([1.25, 1.25, 1.25, 1.])
        self.manifest = self.root / 'runtime_manifest.json'
        self.manifest.write_text(json.dumps(dict(version='0.1.2', wheel_sha256='pinned-wheel',
                                                 model_files={'checkpoint.pth': 'pinned-model'})))
        patch = mock.patch.object(shared, 'BEAST_MANIFEST', self.manifest)
        patch.start()
        self.addCleanup(patch.stop)

    def save(self, path, values, affine=None):
        path.parent.mkdir(parents=True, exist_ok=True)
        nib.save(nib.Nifti1Image(values, self.affine if affine is None else affine), path)

    def test_automatic_dwi_mask_invokes_beast_on_mean_b0_and_records_provenance(self):
        calls = []
        out = self.root / 'out'
        args = argparse.Namespace(dwi=self.root/'dwi.nii.gz', fod=None, spacing=None,
                                  bval=None, bvec=None, brain_mask=None, fa=None, b0=None,
                                  threads=3, modules=['sheets'])

        def command(argv, **kwargs):
            calls.append(list(map(str, argv)))
            self.assertEqual(argv[0], 'beast')
            self.save(Path(argv[3]), np.ones(self.shape, np.uint8))
            return ''

        def frozen_prepare(request, destination, work, run):
            self.save(destination/'anatomy/mean_b0.nii.gz', np.ones(self.shape, np.float32))
            run(['dwi2mask', work/'dwi_fit.mif', destination/'anatomy/brain_mask.nii.gz'])
            self.save(destination/'anatomy/FA.nii.gz', np.ones(self.shape, np.float32))
            self.save(destination/'reconstruction/WM_FOD.nii.gz', np.ones(self.shape+(28,), np.float32))
            return {'mode': 'fixture'}

        with mock.patch.object(shared, 'module') as engine:
            engine.return_value.prepare.side_effect = frozen_prepare
            result = shared.prepare(args, out, self.root/'work', command)
        self.assertEqual(calls, [['beast', str(out/'anatomy/mean_b0.nii.gz'), '--mask',
                                  str(out/'anatomy/brain_mask.nii.gz'), '--device', 'cpu', '--threads', '3']])
        self.assertEqual(result['brain_extraction']['method'], 'BEAST')
        self.assertEqual(result['brain_extraction']['model_files'], {'checkpoint.pth': 'pinned-model'})

    def test_supplied_dwi_mask_bypasses_beast(self):
        args = argparse.Namespace(dwi=self.root/'dwi.nii.gz', fod=None, spacing=None,
                                  bval=None, bvec=None, brain_mask=self.root/'user_mask.nii.gz',
                                  fa=None, b0=None, threads=2, modules=['sheets'])

        def frozen_prepare(request, destination, work, command):
            self.assertEqual(request.mask, args.brain_mask)
            self.save(destination/'anatomy/brain_mask.nii.gz', np.ones(self.shape, np.uint8))
            self.save(destination/'anatomy/FA.nii.gz', np.ones(self.shape, np.float32))
            self.save(destination/'reconstruction/WM_FOD.nii.gz', np.ones(self.shape+(28,), np.float32))
            return {'mode': 'fixture'}

        with mock.patch.object(shared, 'module') as engine, mock.patch.object(shared, 'beast_brain_mask') as extract:
            engine.return_value.prepare.side_effect = frozen_prepare
            result = shared.prepare(args, self.root/'out', self.root/'work', mock.Mock())
        extract.assert_not_called()
        self.assertEqual(result['brain_extraction']['method'], 'Supplied brain mask')

    def test_nonfinite_fa_is_filled_for_registration_without_changing_fod(self):
        args = argparse.Namespace(dwi=self.root/'dwi.nii.gz', fod=None, spacing=None,
                                  bval=None, bvec=None, brain_mask=self.root/'mask.nii.gz',
                                  fa=None, b0=None, threads=2, modules=['sheets'])
        fa = np.ones(self.shape, np.float32)
        fa[0,0,0] = np.nan
        fa[1,0,0] = np.inf
        fa[2,0,0] = -np.inf
        fod = np.ones(self.shape+(28,), np.float32)

        def frozen_prepare(request, destination, work, command):
            self.save(destination/'anatomy/brain_mask.nii.gz', np.ones(self.shape, np.uint8))
            self.save(destination/'anatomy/FA.nii.gz', fa)
            self.save(destination/'reconstruction/WM_FOD.nii.gz', fod)
            return {'mode': 'fixture'}

        out = self.root/'out'
        with mock.patch.object(shared, 'module') as engine:
            engine.return_value.prepare.side_effect = frozen_prepare
            profile = shared.prepare(args, out, self.root/'work', mock.Mock())
        actual = np.asarray(nib.load(out/'anatomy/FA.nii.gz').dataobj)
        np.testing.assert_array_equal(actual, np.nan_to_num(fa, nan=0., posinf=0., neginf=0.))
        np.testing.assert_array_equal(np.asarray(nib.load(out/'reconstruction/WM_FOD.nii.gz').dataobj), fod)
        self.assertIn('fa_missing_values', profile)

    def test_beast_output_must_be_nonempty_binary_and_on_the_b0_grid(self):
        b0 = self.root/'b0.nii.gz'
        self.save(b0, np.ones(self.shape, np.float32))
        for name, values, affine in [
                ('empty', np.zeros(self.shape, np.uint8), self.affine),
                ('probability', np.full(self.shape, .5, np.float32), self.affine),
                ('nonfinite', np.full(self.shape, np.nan, np.float32), self.affine),
                ('wrong_grid', np.ones(self.shape, np.uint8), np.eye(4))]:
            with self.subTest(name=name):
                path = self.root/(name+'.nii.gz')
                def command(argv):
                    self.save(path, values, affine)
                with self.assertRaises(ValueError):
                    shared.beast_brain_mask(b0, path, 2, command)

    def test_beast_failure_is_propagated(self):
        command = mock.Mock(side_effect=RuntimeError('BEAST failed'))
        with self.assertRaisesRegex(RuntimeError, 'BEAST failed'):
            shared.beast_brain_mask(self.root/'b0.nii.gz', self.root/'mask.nii.gz', 2, command)
        command.assert_called_once()


if __name__ == '__main__':
    unittest.main()
