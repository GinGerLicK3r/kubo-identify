# Final report

This is the current report exported from [the Overleaf project](https://www.overleaf.com/project/6b0c53dfff29986c18b3674a) on December 8, 2026. The title page retains the author's December 6 draft date. The TeX, style file and compiled PDF are copied without editorial changes.

- [main_report.pdf](main_report.pdf): the 11-page report compiled by Overleaf and downloaded on December 8.
- [main_report.tex](main_report.tex): report source, including the later introductory explanations and AI disclosure.
- [neurips_2026.sty](neurips_2026.sty): the accompanying style.
- [manifest.json](manifest.json): SHA-256 hashes, file sizes and source provenance.

Build from this directory using XeLaTeX:

```sh
xelatex -interaction=nonstopmode -halt-on-error main_report.tex
xelatex -interaction=nonstopmode -halt-on-error main_report.tex
```

The source uses `fontspec` and therefore requires XeLaTeX or LuaLaTeX. It selects Times New Roman and Arial when available, with TeX Gyre Termes and Heros fallbacks. Font availability and TeX versions can change pagination; a local build is not claimed to be byte-identical to the Overleaf PDF.

The included PDF is the unchanged live Overleaf download, not a reconstruction from the older local draft. The existing local MiKTeX installation reported an incomplete setup before a build could run; no packages were installed. Repository verification checks the exported bytes and PDF page count. All 11 pages were rendered with Poppler and visually inspected during packaging; no visible clipping or overlapping content was found.

The main code and evidence maps are in [the deliverables index](../README.md). Historical report drafts remain outside this folder.
