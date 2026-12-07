# Distribution and third-party materials

The container bundles several independently licensed projects. Their original
terms remain applicable; this page does not replace them or assign a blanket
license to the integration or measurement-engine code.

## Companion release asset

Download the [runtime notices and source materials](https://github.com/schillkg/geometric-organization/releases/download/v0.1.2/geometric-organization-0.1.2-third-party-materials.tar.gz)
alongside the container.

- Filename: `geometric-organization-0.1.2-third-party-materials.tar.gz`
- Size: **12,322,649 bytes**
- SHA256: `0c82ce44004a76b7223cdeb0871e6a1ed6bdc915acf419897deecba4a9e73ff8`

The archive includes the original 0.1.0 companion byte-for-byte, plus the exact
installed BEAST package notices, Python source, locked dependency versions and
model hashes. `BEAST_RUNTIME.md` identifies the BEAST release wheel and model
source. Extract the original companion for the MRtrix/ANTs source archives,
atlas attribution and inherited runtime notices. Keep both sets of materials
with redistributed images. The release page supplies the container checksum.

## FSL atlas restriction

The bundled JHU ICBM-DTI-81 atlas and FMRIB58 FA reference carry the **FSL
noncommercial license**. A public download does not grant commercial-use
permission. Keep `LICENCE.FSL` and the atlas attribution with redistribution;
follow the license's conditions on passing terms and original materials to
recipients. The JHU atlas has its own owner, identified on the official
[FSL license page](https://fsl.fmrib.ox.ac.uk/fsl/docs/license.html).

The image does not contain a FreeSurfer installation or FSL executable suite.
Some third-party Python and graphics libraries retain a historical `/opt/fsl/`
installation prefix; each keeps its own license.

## Other retained references

The unchanged Sheets engine also contains the ENIGMA FA reference and its
historical JHU atlas/lookup table. The [ENIGMA-DTI project record](https://www.nitrc.org/projects/enigma_dti/)
lists ENIGMA-owned resources as Public Domain; this does not replace the separate
FSL/JHU terms. All three files exactly match the primary ENIGMA protocol
repository. The integrated workflow uses the shared FMRIB58/JHU50 registration.

`TEMPLATE_NOTICES.md`, `template-inventory.json` and
`enigma-template-provenance.json` in the companion archive identify every retained
reference, exact hashes, upstream sources and attribution.

## Source and notice coverage

| Component | Included materials |
|---|---|
| MRtrix 3.0.4 | MPL-2.0 license and original source tar; all 1,293 source files verified against the installed source tree. |
| MRtrix 3.0.8 | MPL-2.0 license and exact clean source at commit `a4077b82190706373660d2a43e9329f2590d3422`. |
| ANTs 2.6.5 | Apache-2.0 license and source at installed-version commit `fdce4d2f84b60ac75d7e45aafe18488b1f9f5303`. |
| ITK | Notices for the exact dependency commit pinned by that ANTs source, including third-party notices. The inherited compiled build cache is unavailable, so its compiled revision is not independently verified. |
| BEAST 0.1.2 | Installed package source and metadata, model-file hashes and the pinned release-wheel URL. |
| BEAST CPU dependencies | Installed license texts and package metadata for PyTorch 2.8.0+cpu, nnU-Net 2.8.1 and the locked inference environment. |
| Python, DIPY and scientific packages | Original installed license texts, bundled-library notices and font licenses. |
| Copied system libraries | Package copyright records for all 26 copied files, with exact binary/source package names and versions. |
| Conda runtime libraries | Notices/metadata for all 11 involved package names; FreeType's parent-package license texts recovered separately. |
| uv | MIT and Apache-2.0 license texts matching the installed version. |

MRtrix uses **MPL-2.0**, not GPL. Its exact source archives are provided in the
companion asset so recipients can obtain the source form of the bundled
executables. Original build/configuration scripts are included.

For inherited Ubuntu packages, `SYSTEM_SOURCE_ACCESS.md` supplies versioned
Launchpad source-package links and retrieval instructions. Package tables include
the full inherited OS inventory. Retrieve every file referenced by a package's
`.dsc`, including Ubuntu patches, and verify the published checksums. This is
explicit source-location information, **not an all-package source mirror**.

## Project-authored code

No standalone license file was found for the integration, Sheets, Laminarity or
Dispersion project code in the inspected snapshots. None is invented or inferred
here. Third-party licenses do not automatically grant rights to unrelated
project-authored files; the owner's chosen permission/license statement must be
provided separately.

The companion capture is a documented notice/source inventory. It does not claim
a complete legal audit of every inherited OS binary or statically linked
third-party dependency. Concrete coverage limits are retained in its manifest.
