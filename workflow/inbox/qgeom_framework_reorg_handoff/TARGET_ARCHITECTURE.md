# TARGET_ARCHITECTURE

## Design principle

The core library should know about **physics abstractions**, not papers.

Paper/model-specific code belongs under `benchmarks/` or `examples/`.

The minimal reusable chain is:

\[
\text{Hamiltonian}
\rightarrow
\begin{cases}
\text{raw observable}\\
\text{structural channels}
\end{cases}
\rightarrow
\text{tomography}
\rightarrow
\text{functional discovery}
\rightarrow
\text{verification}.
\]

## Core dependency direction

Allowed:

```text
core
↓
observables    geometry
      \        /
       discovery
          ↓
      validation
          ↓
        results
```

Benchmarks/examples may import all generic layers.

Forbidden:

```text
generic module -> benchmark/paper module
raw observable -> geometry target module
geometry target module -> raw observable implementation
```

## What remains user-specified

For now the user must still provide:

1. Hamiltonian model;
2. raw observable/Kubo definition;
3. candidate structural/geometric channels;
4. spectral coordinates;
5. train/validation/final experimental design.

The framework automates:

1. coefficient tomography;
2. identifiability diagnostics;
3. dependency selection;
4. smooth coefficient learning;
5. continuous-domain checks;
6. final frozen verification;
7. provenance.

Future work may automate the structural grammar more aggressively.
