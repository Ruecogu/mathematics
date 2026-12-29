# Local label reversal and cycle-Wilf equivalence

See answer.pdf for the support-preserving construction, prefix result and classification. The reference for Question 7.1 is the first version of arXiv:2612.29990.

From this directory, with Python 3.10 or newer and assertions enabled, run

    python -B classify.py 10
    python -B independent.py
    python -B attack.py

The first two programs share the single-deletion principle. They must give 226 signatures for six letters through host size ten, with four mergers among 230 representatives. The final four size-ten counts in the literal-erasure check are 3305832, 3307011, 3310215 and 3312433. Compare the printed signatures and the pairs in the manuscript. The third script checks the limitation on occurrence distributions.

An alternative to the full literal-erasure run uses splitcheck.py. In a new working copy run python -B splitcheck.py j for j from 0 through 4, then python -B splitcheck.py sum. Output files are created exclusively.

## Typesetting

Run pdflatex -no-shell-escape answer.tex twice from this directory. Preserve the relative paths. Computational checks are separate from typesetting.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
