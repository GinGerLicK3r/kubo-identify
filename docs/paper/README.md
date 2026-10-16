# Building the physics supplement

These scripts read frozen evidence only. They do not solve Hamiltonians or fit coefficients.

From the repository root, use a Python environment with NumPy and Matplotlib:

```powershell
python docs/paper/make_figures.py
```

Then use an environment with ReportLab:

```powershell
python docs/paper/build_pdf.py
```

The PDF is written to `output/pdf/two_band_kubo_geometry_supplement.pdf`.
Equations, plot images, and the layout audit go to ignored `artifacts/paper_build/`.
`figure_provenance.json` records the exact input hashes and plotted full-grid errors.
The build defaults to Windows Times New Roman, Arial, and Consolas font files.
Set `QGEOM_PAPER_FONT_DIR` to another directory containing the named font files if needed.
The final PDF embeds the fonts. Equations are high-resolution Matplotlib renders;
the learning architecture is drawn as vector graphics.

The supplement deliberately describes LASSO selection and least-squares refitting.
There is no trained neural network in this project. Four saved witnesses per final
Hamiltonian are illustrated separately from the full-grid error summaries.
