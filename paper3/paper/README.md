# Manuscript and supplementary material

LaTeX sources of the paper and of its supplementary material, in the version deposited as preprint version 2
(DOI [10.5281/zenodo.24777542](https://doi.org/10.5281/zenodo.24777542); concept DOI
[10.5281/zenodo.24053693](https://doi.org/10.5281/zenodo.24053693)), with the bibliography `refs3.bib` and the two
PDF files built from them (`paper3_ahp.pdf`, `supplement_fronts_ahp.pdf`):

- `paper3_ahp.tex`: wrapper (class `amsart`), with `intro_ahp.tex` (introduction and main results) and
  `corpo_paper3.tex` (body);
- `supplement_fronts.tex`: supplementary material; `build.sh` derives from it `supplement_fronts_ahp.tex`, which
  differs only in the external document it cross-references.

The figures are read from `../figures/`, where the scripts that draw them are.

```
./build.sh      # pdflatex and bibtex in the right order; requires amsart and revtex4-2
```

The two documents cross-reference each other with the package `xr-hyper` (labels of the supplement appear in the
paper with the prefix `S-`, and labels of the paper in the supplement with the prefix `M-`), so each is compiled
after the other has written its `.aux` file; `build.sh` does this. The map from the statements of the paper to the
scripts of this repository is in [`../RESULTS_MAP.md`](../RESULTS_MAP.md).
