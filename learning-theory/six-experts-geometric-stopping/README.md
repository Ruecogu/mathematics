# Profile error and optimal directions in fixed windows for six experts with geometric stopping

[Zhaoqing Wang (Rueco)](https://orcid.org/0009-0002-2079-666X) · Independent Researcher · 1 January 2027 · v1.0

[10.5281/zenodo.25870128](https://doi.org/10.5281/zenodo.25870128) · [Paper](paper.pdf) · [TeX source](paper.tex) · [License scope](LICENSE)

## Abstract

For the continuous six-expert Bellman equation we estimate the error of the one-leader profile of Calder and Drenska. In units in which the two-expert correction decays as $e^{-g}$ in the lead $g$, the profile error is at most $110e^{-2g}$ and has a matching exponential lower bound on every set of bounded follower spread. We identify complementary directions and take the representative selecting the leader. At strict order the profile ties five representatives. For each nonempty bounded open set of strictly ordered follower scores, there is a fixed length such that the product of any sufficiently distant leader interval of that length and the given set contains a set of positive six-dimensional measure on which every optimal representative selects the leader and exactly one of ranks three through six. We quantify the measure and the losses of the other 28 representatives using a six-pair average at a tie for first place, a comparison barrier and tilted test functions.

## Context

This paper is independent of the two papers on encoder actions.

## Reproduction

Run the following commands in a fresh copy of this directory with pdfLaTeX. This analytic paper has no separate certificate script.

~~~sh
sha256sum -c SHA256SUMS
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
~~~

## Disclosure

The author directed the research, designed the methodology, corrected the course of some exploratory work, and carried out checks. Generative AI assisted with the mathematical research and preparation of the manuscript. The author takes responsibility for the results.

The manuscript and PDF are licensed under CC BY 4.0. Reproduction materials use Apache-2.0.
