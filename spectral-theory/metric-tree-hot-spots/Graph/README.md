# Finite certificates

From this directory run Python 3.9 or later with assertions enabled.

    python -B -I -S verify.py
    python -B -I -S crosscheck.py
    python -B -I -S regression.py
    python -B -I -S certificate.py --full

The JSON input is a list. Each case gives an id, counts [r,s] for the positive and negative sides, a branch (interval, acute or obtuse) and ordered edges. For each side (+ before -) with count n greater than one, list B then a,b,c for j from 1 to n-1, prefixed by the sign and indexed as in verify.py. End with L. If both counts are one the only edge is interval.

Each edge is [label,t,p,i]. Read t as a rational string, possibly a ratio of hexadecimal integers. Use the tangent of the half length for B,a,b and interval, and the tangent of the length for c,L. For L the branch selects the acute or obtuse angle. The odd prime p and square root i of -1 modulo p single out that edge in the rational independence test. Use the angle conventions of the paper. The tests cover these examples only.

For the related fixed-tree classification see the separate manuscript *Prescribed hot spots on a fixed tree*. Its scope includes prescribed labels on a given tree. The present package supplies explicit arithmetic witnesses and the results of the standalone paper.

## Typesetting

Run pdflatex -no-shell-escape hot-spots-standalone.tex twice from this directory. Preserve the relative paths. Computational checks are separate from typesetting.
