#!/usr/bin/env python3
"""Add pinned, CPU-only BEAST to the verified geometric-organization runtime."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import urllib.request

BASE_SHA256 = 'b254a7bd7b5f00a466eefb214a3de69eaa502841245e778592764d4f86de6df1'
WHEEL_SHA256 = 'f914a4b6744d7ce07b4fe3af591c07167dbd21394e746093b20f892aadc58631'
UV_SHA256 = 'c45a44144bf23a2182e143227b4ad0bbe41a2bb7161a637c02e968906af53fd1'
ROOT = Path(__file__).resolve().parent


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 ** 2), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('base', 'wheel', 'work', 'scratch', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    for name, path in vars(args).items():
        setattr(args, name, path.expanduser().resolve())
    for path in (args.work, args.scratch, args.output):
        if path == Path('/nfs2') or Path('/nfs2') in path.parents:
            parser.error('/nfs2 is read-only')
        if path.exists():
            parser.error(f'Choose a fresh path: {path}')
    if sha256(args.base) != BASE_SHA256 or sha256(args.wheel) != WHEEL_SHA256:
        parser.error('Base runtime or BEAST wheel differs from its release pin')
    filesystem = subprocess.check_output(['stat', '-f', '-c', '%T', args.scratch.parent], text=True).strip()
    if filesystem.startswith('nfs'):
        parser.error('Scratch must be node-local')
    args.work.mkdir(parents=True)
    args.scratch.mkdir()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    state = dict(status='building', started_utc=datetime.now(timezone.utc).isoformat(),
                 base_sha256=BASE_SHA256, wheel_sha256=WHEEL_SHA256,
                 paths={name: str(path) for name, path in vars(args).items()})
    record = args.work / 'build.json'
    record.write_text(json.dumps(state, indent=2) + '\n')
    env = os.environ.copy()
    for name, leaf in [('APPTAINER_TMPDIR', 'apptainer'), ('APPTAINER_CACHEDIR', 'cache'),
                       ('SINGULARITY_TMPDIR', 'apptainer'), ('SINGULARITY_CACHEDIR', 'cache'),
                       ('TMPDIR', 'tmp')]:
        env[name] = str(args.scratch / leaf)
        Path(env[name]).mkdir(exist_ok=True)
    try:
        archive = args.work / 'uv.tar.gz'
        urllib.request.urlretrieve('https://github.com/astral-sh/uv/releases/download/0.9.13/'
                                   'uv-x86_64-unknown-linux-gnu.tar.gz', archive)
        if sha256(archive) != UV_SHA256:
            raise ValueError('uv archive differs from its release pin')
        with tarfile.open(archive) as source:
            member = source.getmember('uv-x86_64-unknown-linux-gnu/uv')
            with source.extractfile(member) as stream, (args.work / 'uv').open('wb') as target:
                shutil.copyfileobj(stream, target)
        (args.work / 'uv').chmod(0o755)
        shutil.copy2(args.wheel, args.work / args.wheel.name)
        for name in ('beast', 'check_beast_runtime.py', 'beast-requirements.lock'):
            shutil.copy2(ROOT / name, args.work / name)
        definition = args.work / 'runtime.def'
        definition.write_text(f'''Bootstrap: localimage
From: {args.base}

%files
    uv /opt/beast/uv
    {args.wheel.name} /opt/beast/{args.wheel.name}
    beast /usr/local/bin/beast
    beast-requirements.lock /opt/beast/dependencies.lock
    check_beast_runtime.py /opt/beast/check_runtime.py

%post
    set -eu
    unset PYTHONPATH LD_LIBRARY_PATH
    mkdir -p /opt/beast/build-tmp
    export UV_PYTHON_DOWNLOADS=never UV_NO_CACHE=1 TMPDIR=/opt/beast/build-tmp
    /opt/laminarity/venv/bin/python -m venv --without-pip /opt/beast/venv
    /opt/beast/uv pip install --python /opt/beast/venv/bin/python --torch-backend cpu --requirements /opt/beast/dependencies.lock /opt/beast/{args.wheel.name}
    /opt/beast/uv pip freeze --python /opt/beast/venv/bin/python > /opt/beast/requirements.lock
    /opt/beast/venv/bin/python /opt/beast/check_runtime.py --write-manifest
    rm /opt/beast/uv /opt/beast/{args.wheel.name}
    rmdir /opt/beast/build-tmp
    chmod 755 /usr/local/bin/beast
    chmod -R a+rX /opt/beast

%test
    set -eu
    test_tmp=$(mktemp -d /dev/shm/geometric-runtime-test.XXXXXX)
    trap 'rm -rf "$test_tmp"' EXIT
    export TMPDIR="$test_tmp" MPLCONFIGDIR="$test_tmp/mpl" NUMBA_CACHE_DIR="$test_tmp/numba"
    /usr/local/bin/geo-python /opt/geometric-organization/container/check_runtime.py
    /opt/beast/venv/bin/python /opt/beast/check_runtime.py

%labels
    org.opencontainers.image.title Geometric-Organization-Runtime
    org.opencontainers.image.version 0.1.2
    org.geometric-organization.base-runtime-sha256 {BASE_SHA256}
    org.geometric-organization.beast-wheel-sha256 {WHEEL_SHA256}
''')
        state['definition_sha256'] = sha256(definition)
        command = ['nice', '-n', '10', '/usr/bin/singularity', 'build', '--fakeroot',
                   '--disable-cache', '--mksquashfs-args', '-processors 4',
                   str(args.output), str(definition)]
        with (args.work / 'build.log').open('w') as log:
            subprocess.run(command, cwd=args.work, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        check = ['/usr/bin/singularity', 'exec', '--cleanenv', '--containall', '--no-home',
                 '--no-mount', 'cwd,hostfs,bind-paths', '--pwd', '/', str(args.output),
                 '/opt/beast/venv/bin/python', '/opt/beast/check_runtime.py']
        check[check.index('--pwd'):check.index('--pwd')] = ['--bind', str(args.scratch / 'tmp') + ':/tmp:rw', '--env', 'TMPDIR=/tmp,MPLCONFIGDIR=/tmp/mpl,NUMBA_CACHE_DIR=/tmp/numba']
        engines = check[:-2] + ['/usr/local/bin/geo-python', '/opt/geometric-organization/container/check_runtime.py']
        original = subprocess.run(engines, env=env, check=True, text=True, capture_output=True)
        (args.work / 'engine_check.json').write_text(original.stdout)
        result = subprocess.run(check, env=env, check=True, text=True, capture_output=True)
        (args.work / 'installed_check.json').write_text(result.stdout)
        state.update(status='complete', output_sha256=sha256(args.output),
                     output_bytes=args.output.stat().st_size,
                     finished_utc=datetime.now(timezone.utc).isoformat())
        shutil.rmtree(args.scratch)
    except BaseException as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        record.write_text(json.dumps(state, indent=2) + '\n')
    print(json.dumps(state, indent=2))


if __name__ == '__main__':
    main()
