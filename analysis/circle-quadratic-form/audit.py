"""Check distribution bytes and printed summaries. Never a substitute for a replay."""
import hashlib
import json
from pathlib import Path
import sys
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")
ROOT = Path(__file__).resolve().parent


def integrity():
    manifest = {}
    for row in (ROOT / 'SHA256SUMS').read_text('ascii').splitlines():
        digest, name = row.split('  ')
        assert name not in manifest and name != 'SHA256SUMS'
        assert len(digest) == 64 and (ROOT / name).resolve().is_relative_to(ROOT)
        manifest[name] = digest
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    inputs = json.loads((ROOT / 'sources.json').read_text('ascii'))
    assert len(inputs) == 17 and all(manifest[n] == h for n, h in inputs.items())
    assert {'becker.tex', 'becker.pdf', 'README.md', 'AUDIT.md', 'audit.py',
            'sources.json', 'PROVENANCE.md'} <= set(manifest)
    print('Distribution files checked:', len(manifest), '   Frozen inputs:', len(inputs))


def records(folder):
    from check import check
    status = check(folder)
    assert status['conditional_coefficient'] == '1/155000'
    tex = (ROOT / 'becker.tex').read_text(encoding='utf-8')

    def printed(fields):
        line = '&'.join(map(str, fields)) + r'\\'
        assert tex.count(line) == 1, line

    for degree in (4, 6, 10):
        item = status['low'][degree]
        printed([degree, -item['j'], item['n'], '.' + str(item['ppm'])])
    print('Three probe rows agree with the TeX source.')

    lines = (folder / 'middle-replay.log').read_text(encoding='utf-8').splitlines()
    rows = {}
    for line in lines:
        if line.startswith('PASS '):
            d, n, _, _, ratio, _, _, err = map(int, line.split()[1:])
            debit = (n - 2) * err
            cap = Q(999, 1000) - (Q(1, 1024) - Q(debit, 2**44)) * (
                Q(999, 1000) - max(Q(82, 100), Q(ratio, 10**6)))
            assert d not in rows
            rows[d] = (ratio, debit, cap)
    assert list(rows) == list(range(16, 384, 2))
    for lo, hi in ((16, 126), (128, 158), (160, 318), (320, 382)):
        group = [rows[d] for d in range(lo, hi + 1, 2)]
        printed([f'${lo}$--${hi}$', max(x[0] for x in group), max(x[1] for x in group)])
    assert max(rows, key=lambda d: rows[d][0]) == 318
    for lo, hi, worst in ((16, 158, 144), (160, 382, 366)):
        assert max(range(lo, hi + 1, 2), key=lambda d: rows[d][2]) == worst
    print('Middle rows agree with the TeX source. Least favorable bounds at 144 and 366.')

    groups = ((-48,-9,16), (-9,-3,96), (-3,0,736), (0,2,928))
    labels = [r'$[2^{-48},2^{-9}]$', r'$[2^{-9},2^{-3}]$', r'$[2^{-3},1]$', '$[1,4]$']
    hist = [0]*5
    count = 0
    for line in (folder / 'tail.log').read_text(encoding='utf-8').splitlines():
        if not line.startswith('OK '):
            continue
        i, side, begin, end, degree, *rest = map(int, line.split()[1:])
        depths = rest[:5]
        a, _, n = groups[i]
        x, y = rest[-2:]
        if side:
            x, y = (8 << 112)-y, (8 << 112)-x

        def edge(j):
            exp, slot = divmod(j, n)
            return ((n+slot) << (112+a+exp)) // n

        # Only the reported worst interval of each batch is identifiable.
        k = next(j for j in range(begin, end) if edge(j) <= x < edge(j+1))
        left, right = edge(k), edge(k+1)
        for depth in range(5):
            assert left <= x < y <= right
            if (x,y) == (left,right):
                assert depths[depth] > 0
                break
            mid = (left+right)//2
            if y <= mid:
                right = mid
            else:
                left = mid
        else:
            raise AssertionError('unreachable reported interval')
        hist = [s+t for s,t in zip(hist, depths)]
        count += 1
    assert count == 658 and hist == [10014, 529, 547, 902, 0]
    for label, (a,b,n), row in zip(labels, groups, status['tail']):
        printed([label, 2*(b-a)*n, *row])
    print('Tail summaries agree. Worst intervals located:', count, '   Leaf histogram:', hist)
    print('Record checks passed. This does not certify the unreported leaves.')


if __name__ == '__main__':
    if len(sys.argv) > 2:
        raise SystemExit('usage: python -B audit.py [reference|run-TAG]')
    integrity()
    if len(sys.argv) == 2:
        records(Path(sys.argv[1]))
