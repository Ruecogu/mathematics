# Gaussian total mean curvature of convex sets

Read gaussian.pdf for the sharp threshold and stability statements. The proofs use the full curvature measure. The examples concern individual radii below the threshold.

Run python -B verify_caps.py with Python 3 and mpmath. The 48 comparisons evaluate one and two cones by lateral principal curvature. They serve as numerical diagnostics only. The proofs in the paper do not depend on them.

## Typesetting

Run pdflatex -no-shell-escape gaussian.tex twice from this directory. Preserve the relative paths. Computational checks are separate from typesetting.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
