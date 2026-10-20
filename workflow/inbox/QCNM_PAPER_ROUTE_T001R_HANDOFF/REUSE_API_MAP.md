# Reusable implementation and API map

The prior local T001 static audit found:

```python
RawObservable.evaluate_pointwise(model, state, config)
RawObservable.tensor_metadata()
build_discovery_dataset(...)
tomograph_coefficients(design=(n_spectra,n_measurements,n_channels),
                        labels=(n_spectra,n_measurements))
```

These existing interfaces are authoritative; inspect local code before edits.

If the source/moment proof passes, introduce generic construction code under paths compatible with the repo, conceptually:

```text
src/qgeom/constructions/semiclassical/
    wavepacket.py             # localized Bloch packet, normalized B admixture
    position_operator.py      # i d/dk + connection incl. orbital embedding
    mixed_field_moment.py     # source-grounded E/B energy derivative and m1
    rta.py                    # universal homogeneous kinetic f1/f2

src/qgeom/observables/
    constructed_response.py   # wrapper meeting existing RawObservable protocol

src/qgeom/benchmarks/qcnm_semiclassical/
    paper_source_adapter.py   # SI source-specific coupling/field conventions
    models.py                 # existing S1/S2 from prior frozen config
    calibration.py            # tiny fixed control points only
```

Do not create any module under discovery for this revision. Existing tomography, dependency learning, numerical splines, rational reconstruction, symbolic search, freeze and provenance code remain untouched.

## Core interface concept

```python
class ResponseConstruction(Protocol):
    def evaluate_pointwise(self, model, state, observable, config): ...
    def metadata(self): ...

class ConstructionBackedObservable:
    def evaluate_pointwise(self, model, state, config):
        return self.construction.evaluate_pointwise(model, state, self, config)
    def tensor_metadata(self): ...
```

Metadata must state:

```text
construction = semiclassical_magnetic_wavepacket_mixed_EB
source_version = arxiv:2602.03597v1 / Supp.pdf SHA
source_equation_range = SI.A S1-S20; SI.B S28; SII S35-S42
observable = moment_m1 or m1*f1
field_output = m_z
field_inputs = E_x (and auxiliary B_z for construction)
perturbation_order = [E_x]m or [E_x^2](m*f) sector
sector_completeness = source_defined / TR-integrated / unproved
position_and_orbital_embedding = explicit
charge_convention = electron -e
collision = homogeneous RTA
T, mu, tau, units, envelope_convention, k-derivative_step
```

Raw moment construction may use operator-level interband Berry connections because the wave-packet position operator itself requires them. It must **not** call the geometric tensor candidates `g`, `Omega`, `d_g`, `d_Omega` to manufacture `m1`.

The packet magnetic perturbation can be local to k; its numerical finite envelope needs convergence checks. If a local Hamiltonian jet is insufficient to encode a physically centered packet, say so and use finite wave packets or return blocked. Do not fabricate a local-jet identity.

## Tests only if source proof passes

- one Kubo or Liouville benchmark still uses the same generic dataset builder;
- new semiclassical observable satisfies interface and metadata tests;
- magnetic packet normalizations, gauge phases, center shift, position/origin independence;
- TR parity of m1, f1;
- no geometry/discovery import in the raw label modules.

Changing the generic core requires a short `GENERIC_API_CHANGE_JUSTIFICATION.md`; paper-specific code may live only in the benchmark adapter.
