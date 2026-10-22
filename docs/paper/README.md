# Building the physics supplement

These scripts read frozen evidence only. They do not solve Hamiltonians or fit coefficients.

From the repository root, use a Python environment with NumPy and Matplotlib:

```powershell
python docs/paper/make_figures.py
```

Then use Python and a LaTeX installation with `pdflatex`:

```powershell
python docs/paper/build_pdf.py
```

The PDF is written to `output/pdf/two_band_kubo_geometry_supplement.pdf`.
Vector plots, generated parameter tables, and compiler logs go to ignored
`artifacts/paper_build/`.
`figure_provenance.json` records the exact input hashes and plotted full-grid errors.
`supplement.tex` is the editable paper source. Its native LaTeX equations use
Latin Modern text and math fonts, aligned expressions, and automatic numbering.
The architecture is drawn with TikZ; figures are vector PDFs. The final PDF
contains no rasterized equation images.

The builder runs `pdflatex` twice to resolve references, with shell escape
disabled. It locates `pdflatex` on PATH or in the current user's MiKTeX installation;
set `QGEOM_PDFLATEX` to override the executable. MiKTeX automatic package
installation is disabled. Required packages are `geometry`, `fontenc`, `lmodern`,
`amsmath`, `amssymb`, `graphicx`, `booktabs`, `multicol`, `microtype`, `fancyhdr`,
`tikz`, and `hyperref`. The source includes generated files and plot assets, so
build it from the repository root using the commands above.

This historical supplement describes the LASSO/OLS baseline only, without a
neural model. Later coefficient-learning pilots are documented in the
[four-stage guide](../FOUR_STAGES_AND_OBSERVABLES.md). Four saved witnesses per
final Hamiltonian are illustrated separately from the full-grid error summaries.
