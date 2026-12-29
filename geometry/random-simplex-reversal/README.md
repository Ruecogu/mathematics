# A dimension threshold for stochastic reversal of random simplex volumes

The manuscript uses ordinary simplex volume multiplied by d factorial. A single properly nested pair is compared at all thresholds. The theorem gives an obstruction for dimensions one through three and strict examples in every dimension from four on. Section 3 contains the three-dimensional proof. Only dimension four relies on the supplied rational certificates.

## One-command offline verification

Extract the archive with all files together. In that directory run

    python -B -E -S verify.py

Python 3.9 or later with the standard library suffices. The tested interpreter was CPython 3.13.14. No network, compiler, optimizer or third-party Python package is needed for these checks. The command verifies SHA256SUMS, checks the low-dimensional constants, reruns both checkers and compares their output to the stored transcripts and the 15 table rows in threshold.tex. It also runs reject.py. Success ends with "Offline verification passed." The digest manifest lists all 16 files other than itself. A matching digest checks file integrity, not provenance.

## Direct checks

    python -B -E -S check.py
    python -B -E -S replay.py
    python -B -E -S reject.py

Keep assertions enabled. The programs refuse optimized execution. Both proof checkers validate the row counts, the lengths for each row, the endpoint lists, and the pairing of anchored tangents before doing arithmetic. Expected text outputs are check.out, replay.out and reject.out. The last program tests both entry points with -O, -OO, missing or appended rows, extra or missing coefficients, mismatched endpoints and same-length corruptions. It modifies data only in memory, in fresh interpreters.

## Reading the calculations

* geometry.py evaluates the cone slope integrals, checks constants, tests the independent beta factors against the unsplit moment ratio in 63 cases, and implements the separate four-dimensional half-ball lower sum. For each angle in the outer sum, an integer bisection locates the clipping point. Prefix sums of the powers of the inner angle's tangent evaluate the polynomial part. A small grid is checked by direct summation.
* moments.py computes exact even moments of both projected scales. The highest indices needed are 12 for the free law and 52 for the anchored law.
* Each of the 14 rows in witness.txt starts with the free threshold in units of 1/100000. The remaining 12 or 10 integers give Laurent coefficients in units of 1/10^24, in the basis x^-1, 1, x^2, x^4, ... . The test in lower.py checks a lower bound on both subintervals of the support.
* Each of the 20 rows of anchor.txt starts with the common tangent point and the endpoint in units of 1/100000. The remaining integers give Chebyshev coefficients in units of 1/10^12, in the basis T_j(1-2x^2) starting at j=0. Rows are paired. The program anchor.py uses at most 53 coefficients per row. Convexity and the common tangent extend the endpoint results over each complete interval, as proved in Section 8.
* check.py applies the polynomial tests, checks the endpoint gaps and the remaining tail. The first ten numeric rows report the two endpoints, common tangent and both margins rounded down after scaling by 10^6. The last five rows give the two endpoints, the moment index and the margin rounded down after scaling by 10^12.
* replay.py uses the same data and no local Python modules. It computes the cone moments via recurrences, expands Chebyshev polynomials by a binomial formula and checks signs after a fractional linear substitution with subdivision. This tests a different implementation of the same Bernstein positivity criterion. It omits the separate half-ball calculation.

These programs verify finite arithmetic. The geometric reductions, limiting arguments and bibliographic attributions require mathematical review. The coefficient search is unnecessary and is omitted. The cutoff for the size of the local perturbation is existential.

## Typesetting

Copy threshold.tex to an empty build directory. Run this command twice in that directory with the indicated MiKTeX flags.

    pdflatex -disable-installer -no-shell-escape -interaction=nonstopmode -halt-on-error threshold.tex

The bibliography is inline. The source uses the article class, T1 font encoding, Latin Modern, amsmath, amssymb, amsthm, xcolor and pdfTeX link primitives. The shipped PDF is the two-pass build. Rebuilding may change document timestamps and hashes. Keep rebuilt files separate from the verification directory.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
