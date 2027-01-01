# Encoder Actions and Access to Side Information in Lossy Source Coding

[Zhaoqing Wang (Rueco)](https://orcid.org/0009-0002-2079-666X) · Independent Researcher · 1 January 2027 · v1.0

[10.5281/zenodo.25870124](https://doi.org/10.5281/zenodo.25870124) · [Paper](main.pdf) · [TeX source](main.tex) · [License scope](LICENSE)

## Abstract

An encoder selects an entire action sequence from an independent and identically distributed source block. A memoryless channel then produces side information for the decoder. How much does it help to let the encoder see the same observation before sending its message? For the closed switch we give an exact regularized formula, including at the minimum cost and distortion boundaries. It permits arbitrary local source laws subject to a single average marginal constraint. For the open switch, full support of the channel gives a single-letter formula at minimum distortion, even when the sets of acceptable reconstructions overlap. What conditions on the channel and distortion measure ensure single-letter optimality above this minimum? At any distortion, a message carrying sublinear conditional information about the observation given the source and the seed can be replaced by an open-switch message with vanishing per-symbol overhead. On one full-support channel the two operational rates differ by more than $0.40684942729$ nats per symbol, and even the closed-switch optimization over local blocks of length at most fifteen misses an achievable rate by more than $0.00121$. Both strict inequalities persist, with slightly smaller margins, in one ordinary Hamming problem at positive distortion.

## Context

The companion paper gives a counterexample to single-letter optimality in the open-switch problem discussed in Section 6.

Companion paper — [10.5281/zenodo.25870127](https://doi.org/10.5281/zenodo.25870127) · [Information in the Pairing: Encoder Actions and Noncausal State Communication](https://github.com/Ruecogu/mathematics/tree/main/information-theory/information-in-the-pairing).

## Reproduction

Run the following commands in a fresh copy of this directory with pdfLaTeX and Python 3.10 or later (standard library only). Keep assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
python -B -X utf8 verify.py
~~~

The final line reads “Both request-distortion gaps certified.”

## Disclosure

The author directed the research, designed the methodology, corrected the course of some exploratory work, and carried out checks. Generative AI assisted with the mathematical research and preparation of the manuscript. The author takes responsibility for the results.

The manuscript and PDF are licensed under CC BY 4.0. Reproduction materials use Apache-2.0.
