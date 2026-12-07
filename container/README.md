# Container build

Version 0.1.2 adds BEAST 0.1.2 for whole-brain extraction from the analysis-grid
mean b0. The CPU inference environment and model are bundled in the image.
`--brain-mask` supplies an aligned input-grid mask instead.

Build the BEAST runtime from the pinned integration runtime and release wheel.
The builder verifies both SHA256 pins and installs the locked CPU dependencies.

```sh
python3 container/build_beast_runtime.py \
  --base /project/geometric-runtime-0.1.0.sif \
  --wheel /project/animal_brainmask-0.1.2-py3-none-any.whl \
  --work /project/build/beast-runtime-unique \
  --scratch /dev/shm/geometric-beast-runtime-unique \
  --output /project/geometric-runtime-0.1.2.sif
```

Install the application on that runtime.

```sh
python3 container/build.py \
  --runtime /project/geometric-runtime-0.1.2.sif \
  --runtime-record /project/build/beast-runtime-unique/build.json \
  --work /project/build/application-unique \
  --scratch /dev/shm/geometric-application-unique \
  --output /project/geometric-organization-0.1.2.sif
```

The runtime checks verify the original Sheets, Laminarity and Dispersion source
hashes and package versions, plus BEAST's package version, model hashes and
CPU-only PyTorch. The application builder verifies the installed source manifest.

All work, scratch and image destinations must be fresh. `/nfs2` is read-only.
Build scratch must be node-local, with sufficient space for the extracted
runtime and dependency installation. Memory-backed `/dev/shm` is supported.

The original integration runtime can be rebuilt with `build_runtime.py` from
the SHA256-pinned Dispersion and Sheets release images. Its source pins and
isolated interpreter checks remain in that script. The version 0.1.1 build
workflow and release records are available at the `v0.1.1` tag.
