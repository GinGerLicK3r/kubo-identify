# SOURCE_AND_INFORMATION_BOUNDARY

## Allowed

The local implementation may use:

- the current repository and its existing T001/T002 raw Kubo code;
- the accepted T002 spectral-projector geometry backend;
- cached T001/T002 raw datasets with provenance checks;
- the raw matrix Kubo observable already implemented;
- standard numerical information about cubic B-splines, sparse matrices, FISTA/proximal group-lasso methods;
- the task/config files in this handoff.

## Not allowed as training/model-design input

Do not use:

- Mitscherling's final decomposed conductivity formula;
- the T001/T002 learned coefficients as targets or initialization;
- the online advisor's post-hoc identification of \(\pi,\pi,2\pi\);
- the old selected gap-power support to prune or favor channels;
- paper-specific spectral weights `Ipp`, `Imm`, `Ipm` as learner inputs;
- any manually constructed inverse-gap or gap-power coordinate.

Because the repository has already been exposed to T001/T002 outcomes, T003 is **not** source-blind in a historical sense. The purpose is to validate the new method under a strict no-answer-use implementation boundary.

## After local freeze

The local return should contain numerical coefficient surfaces only. The online advisor will compare them with the paper/source formula after receipt.
