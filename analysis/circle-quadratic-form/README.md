# Integer certificates for Becker's circle quadratic form

**Version 4.1.** Start with [the English paper](becker.pdf) and [the source audit guide](AUDIT.md). See also the [TeX source](becker.tex) and the [published problem, Conjecture 1.1 on p. 2145](https://ems.press/content/serial-article-files/51571#page=1).

See [computational provenance](PROVENANCE.md). This package is self-contained for offline replay. Read Appendix A for the earlier sign convention and Appendix B for all scalar meshes and cap parameters.

## Scope of the result

Theorem 3 is an analytic implication. Corollary 5 uses the finite arithmetic checks reported in Section 8. For independent sign changes in all three arguments and with the unscaled weight of the paper, four times the quadratic form controls the squared weighted distance to constants with coefficient 1/155000. The zero block is allowed one exceptional direction. The paper identifies why a constant can remove it and why Q(f) = 0 then forces a constant. There is no coordinate bandwidth cutoff and no uniform unweighted gap. The analytic reduction, its match to the implementation, and arithmetic integrity all require review.

## Rebuild in a new writable copy

The mathematical inputs are the supplied sources and two JSON lists of arbitrary integer witnesses. No old binary, checkpoint, table, project code, reference transcript, network service, NumPy or other Python package is needed. Use Python 3.10 or later with assertions enabled and a local Rust compiler with integer square roots. The tested configuration was CPython 3.13.14 and rustc 1.97.1 on 64-bit Windows. MSVC targets use rust-lld and local system import libraries. The scripts resolve the compiler using RUSTC, rustup which rustc or PATH. They do not invoke a package manager for installation. Use an installed toolchain. A short extraction path can help on Windows.

Run in the extracted directory. Use an unused alphanumeric ASCII label instead of fresh if repeating. Stop on any nonzero exit. Do not use Python -O or set PYTHONOPTIMIZE.

```text
python -B audit.py
python -B compile.py fresh
python -B replay.py fresh mid
python -B replay.py fresh low 2
python -B replay.py fresh tail 5
python -B check.py run-fresh
python -B audit.py run-fresh
```

The first command verifies the packaged file digests. The second creates run-fresh and builds an executable in it with overflow checks. Never use a build folder supplied by another person. The next commands write new logs exclusively and send the middle table through standard input. The two low groups can run concurrently. Tail worker count is adjustable. Each band must exit successfully. The last two commands check transcripts, eight corruption controls and agreement with the article tables. They cannot replace the source replay. A failed sufficient test leaves the corresponding bound open. A command interrupted before all required rows have passed supplies no complete certificate.

To verify the primary low and tail tests separately without Rust, run the following in the package root. The tail entry point fixes the threshold at 160 and specifies all four grids. Running tail/verify.py directly uses other defaults.

```text
python -B low/verify.py rank
python -B low/verify.py trial
python -B tail/proof160.py 5
```

The two low groups have 5 and 3 distinct PASS records respectively and finish with crosscheck PASS for their own group. The tail must print all 658 OK records without repetition and four PASS records. Log ordering across tail workers is arbitrary. The wrapper adds the exit marker expected by check.py. The four middle ranges contain 56, 16, 80 and 32 degrees. Only the first two are required if the tail is accepted from 160 onward.

## Shorter tests and diagnostics

```text
python -B check.py
python -B checks.py
python -B low/stress.py
python -B tables_check.py
python -B compare.py
```

* check.py with no argument reads the supplied reference logs. It checks keys, counts, selected bounds and rational comparisons. Use `python -B audit.py reference` to compare those logs with the paper. The tail recursion and the ordered updates in the executed loops establish coverage. A transcript is not a certificate for the underlying cell operations.
* checks.py uses rational arithmetic for constants, selected algebraic identities and a counterexample to an incorrect binary64 rounding argument. The counterexample is an exact simulation with fractions.
* low/stress.py checks selected rational phase values, odd polynomial floors, signed residuals and end bounds.
* tables_check.py recomputes brackets at all positive scalar nodes by rationalizing the parameters, changing the precision and using a different arctangent identity. This test shares the AGM identity and input coordinates. It does not depend on table files.
* compare.py directly sums capped heights on the two least favorable batch minima of each section and side. It uses the supplied tail log for selection. Use `python -B compare.py run-fresh` for fresh data. The last three fields compare one, two and four increments on the same grid.
* A longer diagnostic is `python -B low/wide.py`. It reruns degree ten with wider critical brackets. Its signed numerator differs from the main one. Use the primary trial log for the paper.

The distribution contains no floating-point search program. The low proposals were originally found numerically. They now play the role of freely chosen integers, subject to full structural checks and recomputation. The verifier does not assume that those values approximate any exact optimizer. The only operations on which the numerical inequalities depend are exact integer and rational operations, including integer square roots and directed integer divisions. This statement concerns the arithmetic of the certificate, not internal scheduling and operating-system services.

SHA256SUMS covers all other distribution files. sources.json covers the source files and integer witnesses checked by the build and replay drivers. Digests identify files, not mathematical correctness. The PDF is included. To recompile it without changing the distribution, copy only becker.tex into a separate empty typesetting directory. On MiKTeX, run both passes there.

```text
pdflatex -disable-installer -no-shell-escape -halt-on-error -interaction=nonstopmode becker.tex
pdflatex -disable-installer -no-shell-escape -halt-on-error -interaction=nonstopmode becker.tex
```

The article uses pdfTeX primitives for bookmarks, the article class, T1 fonts, Latin Modern, the AMS packages and url. No external figures or bibliography files are needed. PDF metadata and font versions may affect byte equality. The supplied digests identify the distributed files. A clean run verifies inequalities independently of PDF bytes.


## Expected results and failure reports

Expect eight low degrees, 184 middle degrees and 658 tail batches. The degree-zero negative count is one. Degrees 4, 6 and 10 require the extra signed probe comparison. The weakest final middle bounds are at 144 and 366. The last tail group has minimum indicator 1592. The coefficient printed by check.py is 1/155000. The supplied reference/summary.json is the parsed summary, not a proof input.

For a discrepancy, retain the package digest, interpreter and compiler versions, compiled binary digest record, command, exit code and failing row or batch. A hash mismatch, an interrupted computation and a failed mathematical bound are distinct findings. To isolate the primary computation from the reference transcripts, copy sources.json and only its seventeen named inputs into a new directory preserving their paths, then run the compile, replay and check commands there. The optional audit.py commands require the full package and are omitted in this reduced setup.

## Typesetting

Run pdflatex -no-shell-escape becker.tex twice from this directory. Preserve the relative paths. Computational checks are separate from typesetting.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
