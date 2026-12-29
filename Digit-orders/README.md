# Digit orders and mixtures of signed intervals

Open [digit-orders.pdf](digit-orders.pdf) for the paper. The corresponding TeX source is included.

The paper studies a reduction for mixtures of signed intervals, then treats order scores, cut tests and exact prefix discrepancy in a single framework. Sections 7–9 include the six-move example, the corrected comparison, the sharp ternary maximum and the odd-alphabet mean square. The finiteness of the asymptotic coefficient remains open in this paper.

Comparisons with Proposition 2.1 and Remark 2.6 refer to [Franks, arXiv v3](https://arxiv.org/pdf/1811.01102v3). The [dissertation](https://colefranks.github.io/images/site-ThesisPhD.pdf) uses a different constant. The numerical counterexample leaves the three- and six-permutation lower bounds intact.

## Exact checks

Run `python -B check.py`. The program checks the two short plays, the signed rectangle and the common witness for 8,000 odd triples. At depth 51 it uses the least eligible child to break ties. The 1,247 states represent all 3^51 paths and give maximum 18 in both order families. The direct small-cube mean-square minima are 7/9, 20/27 and 6/5. A separate loop checks the parity strategy through depth 60 for six alphabet sizes.

## Reproduction

Use Python 3.11 or later with assertions enabled. The scripts use only the standard library. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode digit-orders.tex
pdflatex -halt-on-error -interaction=nonstopmode digit-orders.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
