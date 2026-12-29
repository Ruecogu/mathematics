# Sharp extinction asymptotics for the Moran process on megastars

Open [megastars.pdf](megastars.pdf) for the paper. The corresponding TeX source is included.

Version 3.4. The paper varies all three parameters of the [megastar construction](https://arxiv.org/abs/1512.05632v2). The uniform initial law and the reservoir initial law have different asymptotic corrections. The optimal constant is a lower limit over triples.

## Recurrences and finite lower bounds

Run `python -B recurrences.py`. The program checks the two clique increment formulas and the deficit identity on 8,320 parameter and state combinations. It then evaluates the four strict lower bounds in Section 7 using rational arithmetic and integer roots. The output columns give k, a, the integer part of the bound on 2a times the reservoir extinction probability, and its fractional part (displayed as a decimal). The integer parts are 64, 8055, 192703041 and 6169553537944.

The computation evaluates the bounds derived in the paper. It does not solve the full population chain. The timed estimate for the auxiliary process in Appendix B has separate hypotheses.

## Reproduction

Use Python 3.11 or later with assertions enabled. The scripts use only the standard library. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode megastars.tex
pdflatex -halt-on-error -interaction=nonstopmode megastars.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
