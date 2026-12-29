"""Failure checks run in fresh interpreters. All mutated data stay in memory."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions. Do not use -O or -OO.")

# Exercise actual entry points. Only the requested coefficient file is patched.
BOOT = """
import sys, runpy
from pathlib import Path
entry, target, mutation = sys.argv[1:]
read = Path.read_text
def changed(self, *args, **kwargs):
    source = read(self, *args, **kwargs)
    if self.name != target:
        return source
    lines = source.splitlines()
    if mutation == "short":
        lines = lines[:-1]
    elif mutation == "extra":
        lines.append(lines[-1])
    elif mutation == "long":
        lines[0] += " 0"*55
    elif mutation == "empty":
        lines[0] = " ".join(lines[0].split()[:(2 if target == "anchor.txt" else 1)])
    elif mutation == "pair":
        lines[1] = "701 " + " ".join(lines[1].split()[1:])
    elif mutation == "endpoint":
        lines[0] = "999 " + " ".join(lines[0].split()[1:])
    elif mutation == "spoof":
        p = lines[0].split()
        p[2] = str(10**70)
        lines[0] = " ".join(p)
    else:
        raise ValueError(mutation)
    return chr(10).join(lines)+chr(10)
Path.read_text = changed
runpy.run_path(entry, run_name="__main__")
"""

def reject(args, why):
    proc = subprocess.run([sys.executable, "-B", "-E", "-S", *args],
                          cwd=Path(__file__).resolve().parent,
                          capture_output=True, text=True)
    if (proc.returncode == 0 or why not in proc.stderr
            or "All checks passed." in proc.stdout or "Replay passed." in proc.stdout):
        raise RuntimeError((args[-3:], proc.returncode, proc.stdout, proc.stderr))

for entry in ("check.py", "replay.py"):
    for flag in ("-O", "-OO"):
        reject([flag, entry], "RuntimeError: Enable assertions")
    for name in ("anchor.txt", "witness.txt"):
        for kind, why in (("short", "row count"), ("extra", "row count"),
                          ("long", "coefficient count"), ("empty", "coefficient count")):
            reject(["-c", BOOT, entry, name, kind], f"ValueError: {name}: {why}")
        reject(["-c", BOOT, entry, name, "spoof"], "AssertionError")
    reject(["-c", BOOT, entry, "anchor.txt", "pair"], "ValueError: anchor.txt: incomplete")
    reject(["-c", BOOT, entry, "witness.txt", "endpoint"], "ValueError: witness.txt: threshold")
    print(entry, "rejected 14 invalid runs, including two same-length polynomial corruptions.")
print("All 28 rejection tests passed.")