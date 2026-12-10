# Automatic spectral dependency selection (T003R2)

The generic selector compares constant, first-coordinate, second-coordinate,
and full two-coordinate spline classes for every coefficient. It reuses the
T003R measured table and full-2D path, with a retained design condition <=1e4.
Among validation-acceptable classes it chooses the fewest raw coordinates, then
validation error, parameter count and larger smoothness for exact ties.

The data selected C_plus(xi_plus), C_minus(xi_minus), and C_g(xi_plus,xi_minus).
Validation errors were 0.138417555%, 0.028427487%, and 0.918710140%; reserved
spectral errors were 0.047764728%, 0.016962181%, and 0.369767774%. Both freezes
were written before the next reserved evaluation and remain valid records.

The task nevertheless FAILED frozen M7/M8 transfer: nine of ten blocks exceed
1%, with 57.707548783% equal-block RMS against <0.5%. The functions are not an
accepted general response formula. Both Hamiltonians and the 19 spectral-final
points are exposed and cannot be fresh tests after retuning. No parameters or
thresholds were changed after exposure; all errors and datasets are preserved.

Read workflow/outbox/MITS_DC_T003R2/report.md for the complete evidence, exact
commands, provenance and limits. The new generic module is spectral_dependencies.py,
using the unchanged coefficient-table spline and tomography modules. Common API:
model.coefficient(name, **raw_coordinates), model.predict(spectral), save/load.
Only each coefficient's frozen coordinates reach its spline; irrelevant declared
coordinates are ignored. This is functional variable selection, not selection
over supplied energy functions. No neural or symbolic method is introduced.

Do not rerun the completed stages, bypass STOP, refit exposed tests, or start
symbolic distillation. Return for review; no next task is authorized.
