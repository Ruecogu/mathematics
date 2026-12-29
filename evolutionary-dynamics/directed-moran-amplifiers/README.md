# Optimal directed amplifiers for the Moran process under degree and arc constraints

Open [directed.pdf](directed.pdf) for the paper. The corresponding TeX source is included.

Version 3.4. The initial mutant is uniform. The population graph is a strongly connected simple digraph. Time counts every birth–death step. The time comparison fixes the extinction scale.

## Block construction

Run `python -B balance.py`. The program checks the neutral flows, weight bounds and arc count at scales K = 4^t for t from 4 to 12. It tests the two endpoint block sizes and their adjacent interior sizes. Each row gives t, K, total gates, total core vertices, bottom gate flow and arc deficit per block. This is an algebraic test of the block formulas. Expansion and the stochastic estimates use the proofs in the paper.

For the different graph models see [Goldberg et al.](https://arxiv.org/abs/1611.04209v4), [Correia, v2.0](https://doi.org/10.5281/zenodo.25260294) and [Correia, v1.0](https://doi.org/10.5281/zenodo.25288343).

## Reproduction

Use Python 3.11 or later with assertions enabled. The scripts use only the standard library. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode directed.tex
pdflatex -halt-on-error -interaction=nonstopmode directed.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
