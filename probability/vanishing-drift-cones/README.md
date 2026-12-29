# Survival in cones with vanishing drift

Open [dyadic.pdf](dyadic.pdf) for the paper. The corresponding TeX source is included.

Read `dyadic.pdf` first. The problem for an interior drift direction is [Hoang and Raschel, equation (3)](https://arxiv.org/pdf/2612.30979v1#page=3). The paper also treats two scales at a face and gives examples at moment thresholds.

The mathematical supplement `survival.pdf` gives a separate proof for interior drift. It allows a reducible centered walk, gives the criterion for a positive coefficient, tracks the changing covariance exponent and proves the Brownian coefficient directly. It uses a uniform moment strictly above both 2 and the limiting exponent. Its numbering and bibliography are local. With symmetric whitening, its m maps to the main paper's b under A. Both use surface area to normalize the angular eigenfunction. Their moment and accessibility assumptions should be read separately.

## Finite checks

Run `python -B chamber.py` for the supplement. The check uses the chamber coordinates of Appendix B, verifies discrete harmonicity on a finite grid and evaluates the alternating Taylor sum before the jump replacement. The fourth-order coefficient is 384.

Run `python -B verify.py` for the main paper with PyMuPDF available as `pymupdf`. The script checks example moments, constants, wedge differences and the structure of the PDF and TeX source. It checks the local compilation log when present. Compile twice first to include this check. Expect 18 pages, 75 labels and eight distinct external links. PDF hashes may change on compilation.

## Reproduction

Use Python 3.11 or later with assertions enabled. Only the main paper’s document check requires PyMuPDF. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode dyadic.tex
pdflatex -halt-on-error -interaction=nonstopmode dyadic.tex
pdflatex -halt-on-error -interaction=nonstopmode survival.tex
pdflatex -halt-on-error -interaction=nonstopmode survival.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
