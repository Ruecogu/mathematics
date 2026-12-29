# The expected volume of a random tetrahedron in a solid half-ball

This package contains the paper, its source and offline calculation files. The mean in (1) concerns ordinary volume and four independent points sampled by volume in a solid unit half-ball. The paper cites Ferudun for the section integral. It makes no priority claim.

## Replay

Extract all files together. From that directory the full Python test is

    python -B run_all.py

Tested with CPython 3.13.14, SymPy 1.14.0 and mpmath 1.3.0. Leave assertions enabled. No compiler or Wolfram installation is needed for this test. The runner launches six scripts with the same interpreter. A successful run exits with status zero and prints "All six checks passed." See expected.txt for one transcript. The precise numerical residual can depend on the environment. SHA256SUMS covers every other file in the package, with two spaces between the digest and the filename.

1. compare.py checks the correspondence of the two sets of section formulas, gives a reflection counterexample, and computes rational bounds for the expression in (1) and the gap. Its other scalar outputs are bounds for 5F/vol(H), F/4 and 6F, respectively. They do not provide independent estimates for F.
2. verify.py uses reduce_ball.py to construct the arc integrand, integrate twice and reproduce coeff.txt. It checks the compact word expansion, solves the relations with relations.py and simplifies the result to (1). The 1372 arc terms become 1263 when the angular endpoint terms are collected at z=1. The next stages have 2155 terms and 71 final coefficients. A line of coeff.txt gives the exponent of p = i*pi/2, a word (dash for the empty word), then the real and imaginary rational parts of the coefficient.
3. witness.py verifies six integer certificates by addition. See below.
4. control.py checks section moments and distances, then uses a different rational primitive for the outer integration. It starts with the same 2155 terms as the main calculation. It verifies the contribution p^2/2160 from nonempty words at the lower endpoint and the entire table.
5. rank_test.py checks the weight-four ranks and tests selected changes to the relation system. An increased rank rules out a deduction in that system alone. The appendix independently gives 2 XUUY = T + 2R.
6. check.py evaluates the word table numerically via two half-paths and compares it to (1). This is a diagnostic. It does not certify the analytic transformations.

## Checking the period certificates alone

The following command requires only the Python standard library, witness.py, relations.py and witness.txt in the same directory.

    python -B witness.py

Each line in witness.txt contains a label, a positive integer d, then pairs j:b. In the weight of that label, the sum of b times row j must equal d times the following vector. V denotes the paper's V with subscript star.

    DY          2 DY - Q
    XD          6 XD - Q
    XUY         XUY + QL
    XVUY        XVUY - T - R
    XUUY        2 XUUY - T - 2R
    UVXY+UXUY   2 (UVXY + UXUY) - 3T + 2R

Use Q = XY, T = XXXY, QL = shuffle(XY,m) and R = shuffle(XY,mm). Multiplication by 2 in the fifth vector is essential. To regenerate the supplied witnesses on standard output, use `python -B witness.py --generate`. The default checker does no row reduction.

Row numbers start at zero separately for weights n = 2, 3, 4. The matrices have sizes 29 by 10, 140 by 46 and 932 by 218. The paper specifies the linear maps. To reproduce the row order of relations.eqs(n), use the following conventions.

* Enumerate words of a given length in Cartesian product order over the ordered alphabet `01imj`, meaning 0, 1, i, -1, -i. The rightmost position varies fastest. Skip words starting with 1 or ending with 0. Fold columns using the smaller of a word and its conjugate in ASCII order. Conjugation exchanges i and j.
* For each word of length n emit the reversal difference. Immediately afterwards, for a real-letter word, emit the distribution difference. In each case subtract the transformed expression from the original.
* Then take k from 1 through floor(n/2). For every word of length k in the order above, loop over all words of length n-k. Emit the shuffle expansion minus the signed series product. Retain zero rows, duplicates and multiplicities.

## Other ways to check the files

For a separate implementation of the same mathematical method, run the following in a fresh directory containing hemisphere.wl with a local Wolfram kernel. The command was tested with Wolfram Mathematica 12.0 on Windows.

    WolframKernel.exe -noinit -noprompt -script hemisphere.wl

It writes a timed log to hemisphere.txt in the working directory. It exits with status 2 if that file already exists. Success gives status zero and a final DONE entry. This implementation constructs the integrands from the section formulas and projects the period combinations onto nullspaces. It reads no Python tables.

To typeset the paper, run this command twice in a separate directory containing just halfball.tex. The links use pdfTeX primitives.

    pdflatex -interaction=nonstopmode -halt-on-error halfball.tex

The source uses the article class, T1 font encoding, Latin Modern, amsmath, amssymb, amsthm and xcolor. The bibliography is inline. PDF timestamps and font versions may differ on a rebuild.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
