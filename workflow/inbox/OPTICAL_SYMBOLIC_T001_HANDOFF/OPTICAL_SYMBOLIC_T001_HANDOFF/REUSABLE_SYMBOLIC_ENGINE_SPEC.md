# Reusable symbolic engine — implementation architecture

## Objective and boundary

This is a general module acting on numerical tables:

\[
\{(s_{1j},\ldots,s_{dj},c_j)\}
\longrightarrow F(s_1,\ldots,s_d),
\]

without knowing what a Hamiltonian, Kubo correlator, quantum metric, or Berry curvature is.

Benchmark code owns microscopic input and structural labels. The generic expression engine owns syntax trees, rational reconstruction, numerical fitting, evaluation, complexity, selection and serialization.

## Public object contracts

Recommended (rename to fit the checked-out repository, but retain semantics):

```python
@dataclass(frozen=True)
class SymbolicDataset:
    raw_coordinates: dict[str, np.ndarray]
    values: np.ndarray
    sample_role: str             # train / exposed_development / fresh_test
    numerical_noise_scale: float
    provenance: dict

@dataclass(frozen=True)
class SymbolicSearchConfig:
    operator_set: tuple[str, ...]
    max_tree_ops: int
    beam_width: int
    max_unique_expressions: int
    polynomial_degree_schedule: tuple[tuple[int,int], ...]
    parameter_cap: int
    numeric_acceptance: dict
    domain_bounds: dict[str,tuple[float,float]]
    seed: int

@dataclass
class SymbolicCandidate:
    expression_ast: object
    expression_text: str
    latex: str
    variable_names: tuple[str, ...]
    parameters: dict[str,float]
    domain_conditions: dict
    operation_count: int
    fitted_constant_count: int
    numerator_degree: int|None
    denominator_degree: int|None
    metrics: dict
    provenance: dict
    status: str
    def predict(self, coordinates): ...
    def to_spec(self): ...
    @classmethod
    def from_spec(cls, spec): ...
```

The engine is independent of dimensionality for expression trees; rational polynomial search must impose an explicit parameter cap when `d>2` to avoid combinatorial explosions.

## Canonicalization

- Tokenize expressions into an AST, not Python `eval` or string replacement.
- Commute and associate additions/multiplications canonically for duplicate detection.
- Normalize signed rational coefficients and repeated factors.
- Reject operations outside the grammar; reject undefined evaluations.
- Use symbolic simplification as a diagnostic and for complexity after fitting, not as a shortcut to insert known physical answers.
- Count all arithmetic operations in the final simplified AST; report the cost of free parameters separately.

## Rational algorithm

- Enumerate generic monomials with total degree ≤ `p`, similarly for `q`.
- Normalize `Q(x_anchor)=1` to eliminate the overall rescaling gauge.
- Construct a coefficient-fitting matrix from `c_j Q_j-P_j=0`.
- Column-scale; solve with rank-revealing QR/SVD; record singular values and effective rank.
- Evaluate true output errors in the **original** `c` units, not only cross-multiplication residual.
- Reject rank-deficient gauges, spurious pole/zero cancellations, and nonfinite predictions.
- At most two prescribed error-reweighted linear refits; no unconstrained nonlinear pole fitting in this checkpoint.
- After fitting: rationalize simple constants if independently tolerable, clear common factors, normalize a chosen exact sign/scale convention, emit a compact AST.

## Objective/selection

Keep a Pareto frontier of `(operation_count, parameter_count, true development error, conditioning)` rather than only the lowest training loss. A candidate is eligible only if its *microscopic* reconstruction and coefficient tests pass.

A simpler valid candidate beats a more complicated valid candidate. Do not stop on the first improvement in error or overfit residuals using arbitrary high degree.

## For future models

The interface should later accept independent variables beyond energies, such as frequency, temperature and scattering rate. Other mathematical families (roots, exponentials, integrals) can be added through a versioned grammar; do not pretend `+,-,*,/` spans all physical formulas.

An exact integrand may have basis ambiguities even when every coefficient function is exactly represented. The symbolic module only identifies functions relative to the supplied, identifiable structural basis.
