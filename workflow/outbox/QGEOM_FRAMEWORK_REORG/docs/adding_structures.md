# Adding structures

Structures depend on band/projector state and declared structural configuration. Energy coefficients remain separate learned functions: use `gxx` and raw energies rather than embedding the desired energy weight into the structural channel.

```python
from qgeom.geometry import (
    spectral_projector_derivative, quantum_metric_from_projector_derivatives,
)
from qgeom.geometry.structures import StructuralChannel
from qgeom.discovery.grammar import StructureGrammar

def metric_xx(bands, config):
    dp = spectral_projector_derivative(
        bands.energies, bands.vectors, bands.derivatives[0], config['band'],
    )
    return quantum_metric_from_projector_derivatives(dp, dp)

channel = StructuralChannel('gxx', ('x', 'x'), 2, metric_xx)
grammar = StructureGrammar([channel], max_derivative_order=2,
                           symmetry_constraints=(('x', 'x'),))
```

The registry preserves order, checks uniqueness/derivative caps, optionally restricts allowed signatures, and rejects nonfinite or substantially complex columns in this real-coefficient API. It does not infer physical symmetries or generate combinations. Supply vetted contractions manually; future automation must retain a candidate cap.

Test Hermiticity, eigensystem reconstruction, phase invariance, independent projector/matrix-element identities and isolated-band gaps. New finite-difference structures need a separately authorized discretization study; this task only preserves Q1's existing path on a tiny grid. Never loosen gaps or thresholds to obtain a pass.

The Q1 structural adapter adds metric derivatives to `BandState.context` without calling the raw kernel. The DC adapter provides separate band-velocity squares and a metric. Coefficient names and structural column order must agree at prediction time. Import-boundary tests check separation. Changing structures invalidates a model freeze; previously exposed test families do not become fresh.
