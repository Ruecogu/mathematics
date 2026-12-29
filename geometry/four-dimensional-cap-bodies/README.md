# Eight directions illuminate every four-dimensional cap body

Read [the paper](eight.pdf) with the [integer certificate](verification/eight_cert.txt). Theorem 1 gives an upper bound of eight for finite **convex unions** of the ball and its single-tip extensions in four dimensions. Corollary 7 treats the convex hull with at most countably many exterior points when every segment joining two distinct exterior points meets the closed ball. The result does not address unrestricted convex bodies.

## Run both checks

From the extracted directory, use Python 3.10 or later with the standard library. Choose a new sibling directory with about 30 MB free.

~~~text
python -I -B replay.py ../eight-run
~~~

The driver checks [SHA256SUMS](SHA256SUMS), copies the inputs, runs seven commands with assertions enabled and compares each exit code and output with [RESULTS.txt](RESULTS.txt). This transcript records successful runs on CPython 3.13.14 on 28 December 2026, grouped by implementation. The new directory retains run.txt and coverage.txt. After an interruption keep the partial output and use a new directory. A failed enclosure alone does not establish a counterexample.

Both implementations check Lemma 6 on all 119,316 band pairs with repetition. The first accepts 3,438,370 closed intervals and the second 3,416,748. Both cover the same real domains. They share an analytic reduction. The runs do not verify the geometric argument or constitute a formal proof.

## Inspect or rebuild

- [Appendix A](eight.pdf#page=6) describes verify.py and the proof of the continuous bounds. [Notes](verification/NOTES.md) explain the second calculation and the order test.
- To reconstruct the computation independently, start with [SPEC.md](verification/SPEC.md) and the certificate. To run the supplied programs manually, use the commands marked $ in RESULTS.txt in a fresh copy of verification, in order.
- To rebuild the PDF, copy [eight.tex](eight.tex) into an empty directory and run `pdflatex eight.tex` twice there with the AMS and url packages. Preserve the distributed files byte for byte when checking hashes.

## Typesetting

Run pdflatex -no-shell-escape eight.tex twice from this directory. Preserve the relative paths. Computational checks are separate from typesetting.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
