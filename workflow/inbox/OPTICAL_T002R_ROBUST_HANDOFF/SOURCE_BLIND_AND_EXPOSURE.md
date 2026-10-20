# Local source-blind and test-exposure boundary

**Allowed:** optical T001/T002 raw microscopic kernel, occupations, regulator and tensor projection; validated projector/spectral derivatives; six frozen structure names; generic numerical spline/conditioning machinery; source-independent coordinate chart from microscopic pole locations; previously exposed *training and validation* coefficient measurements as training evidence; numerical-failure metadata from T002.

**Forbidden during local learning and selection:** published optical answer formula; online post-failure algebra; tabulated source coefficients; any hard-coded candidate Lorentzian/energy rational form; inspecting fresh spectral-final, independent-jet, OPT_F1/OPT_F2 responses before freeze; tuning on prior T002 exposed reserved sample or failure point; modifying sealed OPT_F1/OPT_F2 models.

The prior online-only review `OPTICAL_T002_ONLINE_REVIEW.md` contains a post-failure formula and must NOT be forwarded to the local Codex running this source-blind test. Local may inspect its own old return/report for execution state, but must not use old reserved response errors to choose a spline parameter.

Historical limitation: T002 was already run and failed, and that fact motivates tighter general-purpose validation. This is not a pristine first attempt, but all T002R validation/holdout evidence is to be independently and prospectively frozen.

New exposure chronology:

1. Freeze all train/validation/final spectral coordinates, seeds, roles, banks, OPT_F1/F2 identifiers, and metric thresholds.
2. Use old exposed train/validation and new TRAIN coefficients for activity/fitting.
3. Evaluate new VALIDATION Kubo labels; select model by **response-level worst-case** criteria.
4. Freeze selected model and source/config/data hashes.
5. Evaluate 96 *new* SPECTRAL_FINAL configurations; stop if any gate fails.
6. Evaluate new 16-jet bank on predesignated 24 of the held-out spectra; stop if any gate fails.
7. Freeze continuous function acceptance only if all preceding gates pass.
8. Open OPT_F1/F2 once, without refitting. Mark exposure permanent even on failure.

Keep every failure. Never backfill or replace reserved tests.
