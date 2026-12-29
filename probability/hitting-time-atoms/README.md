# Atoms of hitting times in reversible chains and the role of the target degree

Open [atoms.pdf](atoms.pdf) for the paper. The corresponding TeX source is included.

The graph estimates track the degree parameter uniformly, including the case where only the target degree is constrained. [He, Theorem 1](https://worldresearchstate.com/research/papers/WRS-P004543/v/1/paper.pdf) gives the fixed-maximum-degree bound. The general reversible-chain examples concern two regimes.

## Graph moments

Run `python -B moments.py`. The program constructs the trees and cubic completions in Section 6 for m from 2 to 5, with and without 14 extra vertices at the target. It solves the grounded graph Laplacian equations for the first and second moments and the visit density using rational arithmetic. It checks the equations by substitution and the edge identity of Appendix B.

The six output columns give m, cubic status, padding, graph order, mean and variance. The two moments should agree within each padding pair. The largest case has 12,096 vertices. These checks cover the constructions only.

## Reproduction

Use Python 3.11 or later with assertions enabled. The scripts use only the standard library. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode atoms.tex
pdflatex -halt-on-error -interaction=nonstopmode atoms.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
