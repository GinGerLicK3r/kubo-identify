# Submission deliverables

The code and evidence are organized around the current final report and slides.

| Folder | Start here |
|---|---|
| [report](report/) | Final report source and compiled PDF |
| [slides](slides/) | Presentation source, supporting assets and compiled PDF |
| [q1_two_band](q1_two_band/) | Known two-band benchmark and two learning methods |
| [multiband_q2](multiband_q2/) | 47-term rational reconstruction and full neural comparison |
| [provenance](provenance/) | Packaging changes and final integrity record |

The [supplementary studies](../side_tracks/) are separate from these main results.
Each evidence manifest records the original experiment path and SHA-256 digest.
All numerical tables are saved results, including failed tests; packaging did
not rerun or scientifically accept those experiments.

Run `python scripts/verify_deliverables.py` from the repository root to verify the
package. See the [root README](../README.md) for environment setup and the
[organization record](../docs/DELIVERABLES_ORGANIZATION.md) for publication scope.
