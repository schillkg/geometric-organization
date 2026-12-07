#!/usr/bin/env python3
"""Verify the bundled BEAST release, model and CPU inference environment."""
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys

import animal_brainmask
import torch

WHEEL_SHA256 = 'f914a4b6744d7ce07b4fe3af591c07167dbd21394e746093b20f892aadc58631'


def main():
    root = Path('/opt/beast')
    model = Path(animal_brainmask.__file__).parent / 'model'
    model_files = {str(path.relative_to(model)): hashlib.sha256(path.read_bytes()).hexdigest()
                   for path in sorted(model.rglob('*')) if path.is_file()}
    if not any(name.endswith('.pth') for name in model_files):
        raise ValueError('BEAST model checkpoint is missing')
    if importlib.metadata.version('animal-brainmask') != '0.1.2':
        raise ValueError('BEAST package version differs')
    if torch.version.cuda is not None or torch.__version__ != '2.8.0+cpu':
        raise ValueError('BEAST requires the pinned CPU-only torch 2.8.0 runtime')
    manifest = dict(version='0.1.2', wheel_sha256=WHEEL_SHA256, torch=torch.__version__,
                    model_files=model_files,
                    packages={dist.metadata['Name']: dist.version
                              for dist in importlib.metadata.distributions()})
    path = root / 'runtime_manifest.json'
    if sys.argv[1:] == ['--write-manifest']:
        path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
    elif json.loads(path.read_text()) != manifest:
        raise ValueError('BEAST runtime differs from its build manifest')
    print(json.dumps(dict(status='passed', version=manifest['version'],
                          model_files=len(model_files), torch=torch.__version__)))


if __name__ == '__main__':
    main()
