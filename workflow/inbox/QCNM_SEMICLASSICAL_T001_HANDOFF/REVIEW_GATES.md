# Stop gates and chronology

**Gate 0 (source completeness):** independently implementable field-dressed wave-packet orbital moment exists, including center correction and perturbative order. Otherwise return `BLOCKED_MICROSCOPIC_MOMENT`.

**Gate 1 (generic interfaces):** construction backend returns a compatible `RawObservable` pointwise result with no geometry imports, correct metadata, tests and previous smoke tests. Otherwise return `FAILED`/`BLOCKED`.

**Gate 2 (physical forward calibration):** RTA, moment, TR, Hermiticity/gaps, field order and gauge tests pass. Source-correct terms through `E_x^2` are complete. Otherwise return `BLOCKED_ORDER_COMPLETENESS` or `FAILED`.

**Gate 3 (geometry representation):** component catalog/allowed contractions built from exactly the four geometric families, checked numerically independent of raw label. If not complete, record `LIBRARY_INCOMPLETE`.

**Gate 4 (pilot tomography, conditional):** fixed design constructed and hashed before labels, rank/conditioning known, pointwise fits attempted with the existing `tomograph_coefficients`. No symbolic search, no paper-answer comparison, no new test families.

Every gate writes a signed/hashed evidence record **before** the next gate opens. A gate's failure is preserved, never tuned away using new models or relaxed thresholds. Numerical implementation can stop at any gate without fictitious downstream success.

The first major scientific risk is **Gate 0**. The original paper describes the corrected moment as coming from wave-packet physics, but the main-text magnetization integral alone is not a complete direct numerical algorithm. A source gap is a valid outcome that should be returned for online physics review.
