# Information in the Pairing: Encoder Actions and Noncausal State Communication

[Zhaoqing Wang (Rueco)](https://orcid.org/0009-0002-2079-666X) · Independent Researcher · 1 January 2027 · v1.0

[10.5281/zenodo.25870127](https://doi.org/10.5281/zenodo.25870127) · [Paper](main.pdf) · [TeX source](main.tex) · [License scope](LICENSE)

## Abstract

An encoder chooses actions from an entire source block before a memoryless channel generates side information for the decoder. How can an action pattern convey information when every individual observation has exactly the same distribution for every message? We encode bits in the matching between two lists of positions. Each list alone is uninformative, yet the two lists together reveal the matching at a rate given by the mutual information of a matched pair. A direct code beats the full single-letter auxiliary optimization for lossy source coding with encoder actions. A second construction uses only binary actions and binary observations, with zero action costs and strictly positive channel entries. Its advantage holds throughout a closed interval of positive distortions. We certify the comparison over all single-letter posterior laws using rational inequalities. Finally, the same construction gives a discrete memoryless channel with noncausal state information on which an independent message can be sent strictly faster than the optimized single-letter state-communication lower bound. For a parallel channel we prove an exact relation between the two operational quantities. Both gaps exceed $0.007$ nats per symbol at a common distortion.

## Context

The companion paper develops the open- and closed-switch formulations. Here the strict separation for the fixed binary example is proved on the closed interval [0.149208933403, 0.1567].

Companion paper — [10.5281/zenodo.25870124](https://doi.org/10.5281/zenodo.25870124) · [Encoder Actions and Access to Side Information in Lossy Source Coding](https://github.com/Ruecogu/mathematics/tree/main/information-theory/encoder-actions).

The Allerton 2012 citation identifies the conference record. The paywalled IEEE full text was unavailable for page-by-page verification. The text examined directly was the [2013 USC dissertation](https://doi.org/10.25549/usctheses-c3-220838).

## Reproduction

Run the following commands in a fresh copy of this directory with pdfLaTeX and Python 3.10 or later (standard library only). Keep assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
python -B -X utf8 verify.py
~~~

Keep main.tex beside verify.py for the 16-row comparison. The last line reads “PASS”.

## Disclosure

The author directed the research, designed the methodology, corrected the course of some exploratory work, and carried out checks. Generative AI assisted with the mathematical research and preparation of the manuscript. The author takes responsibility for the results.

The manuscript and PDF are licensed under CC BY 4.0. Reproduction materials use Apache-2.0.
