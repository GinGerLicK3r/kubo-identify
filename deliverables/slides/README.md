# Final presentation

These are the current slide sources exported from [the Overleaf project](https://www.overleaf.com/project/6b0c53dfff29986c18b3674a) on December 8, 2026. Source files, figures, tables and speaker-note inputs are copied byte-for-byte; this packaging makes no editorial changes.

- [complete.pdf](complete.pdf) is the 17-page main talk compiled successfully by Overleaf on December 8, 2026.
- [complete.tex](complete.tex) is the main presentation entry point.
- `complete-slides/` contains the current main-talk files and symbolic backup slides.
- `slides/` retains the supporting slides referenced by the optional appendix.
- `figures/`, `data/` and `notes/` retain the source dependencies.
- [theme.tex](theme.tex) defines the presentation style.
- [manifest.json](manifest.json) records hashes, file sizes and source provenance.

Build from this directory:

```sh
xelatex -interaction=nonstopmode -halt-on-error complete.tex
xelatex -interaction=nonstopmode -halt-on-error complete.tex
```

The exported entry point uses handout mode, `ShowAppendix=0` and `SlideToPreview=0`. These settings select the full main talk without the supporting appendix. File numbers are not slide numbers: `complete-slides/15.tex` contains three frames, while `complete-slides/16.tex` is commented out. The sources retain the original preview and optional-appendix controls.

All original source bytes are preserved. The nested older duplicate Overleaf project is omitted; it is not an input of `complete.tex`. The existing local MiKTeX installation reported incomplete setup before compilation, and no packages were installed. The included PDF is the live successful Overleaf build of `complete.tex`, downloaded on December 8; its producer is `xdvipdfmx`. Local build equivalence is not claimed. All 17 pages were rendered with Poppler and visually inspected during packaging, including individual checks of dense diagrams and tables; no visible clipping or overlapping content was found.

The main code and evidence maps are in [the deliverables index](../README.md). Supporting slide content records historical studies and should be read together with their original limitations, not as additional results of the final report.
