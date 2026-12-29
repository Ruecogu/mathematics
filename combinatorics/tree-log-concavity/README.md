# Sharp asymptotics for runs of log-concavity failures in trees

The paper concerns consecutive strict failures in the sequence of independent set counts of a tree. Both endpoints of a run may vary. The upper bound also applies to forests. The diameter and degree restrictions are stated in the paper.

The manuscript and its proposed proof were generated using AI. The accompanying calculations test finite examples. They do not establish the asymptotic constants, the diameter transition or the smoothing argument. No priority claim is made.

## Reproduce the examples

Extract the files together and run the following command in the extracted directory with Python 3.9 or later (standard library only, tested with CPython 3.13.14).

    python -B -E -S checks.py

Keep assertions enabled. Compare the four output lines with expected.txt.

* The height test constructs a tree level by level from specified branching numbers and checks the height and size bounds.
* The path test compares the independence polynomial recurrence with the binomial formula and tests the even-path adjustment.
* The frequency test checks the scale selection on a rational grid using 22/7 as an upper bound for pi.
* The dyadic examples compare four moments across residue classes and test strict inequalities after convolution with the quadratic weights. Dropping the width-one terms produces a parity obstruction. The reported lengths are for the ideal examples.

## Typeset the paper

Copy sharp.tex to a separate build directory and run the following command twice there.

    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error sharp.tex

The source uses pdfTeX link primitives, the article class, T1 font encoding, Latin Modern, amsmath, amssymb, amsthm, microtype and xcolor. The bibliography is inline. Rebuilt PDFs may differ in metadata and font versions.

SHA256SUMS lists every other file in this directory. From the original extraction directory, run 'sha256sum -c SHA256SUMS' if GNU coreutils is available.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
