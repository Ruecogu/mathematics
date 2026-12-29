"""Check the distribution and run both certificate verifiers in a new directory."""
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
INPUTS = ("audit.py", "verify.py", "independent.py", "antipodal.py", "eight_cert.txt")
STEPS = (
    "audit.py", "verify.py", "-u independent.py 0 260",
    "-u independent.py 260 400", "-u independent.py 400 488",
    "audit.py coverage.txt", "antipodal.py",
)


def check_package():
    expected = {"eight.tex", "eight.pdf", "README.md", "replay.py", "RESULTS.txt",
                "verification/SPEC.md", "verification/NOTES.md"}
    expected.update("verification/" + name for name in INPUTS)
    expected.update({"LICENSE", "LICENSES/Apache-2.0.txt", "LICENSES/CC-BY-4.0.txt", ".gitattributes"})
    for line in (ROOT / "SHA256SUMS").read_text("ascii").splitlines():
        digest, name = line.split("  ", 1)
        if name not in expected or sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit("Unexpected or changed file: " + name)
        expected.remove(name)
    if expected:
        raise SystemExit("Missing manifest entries: " + str(sorted(expected)))


def main():
    if sys.version_info < (3, 10) or not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use Python 3.10+ with assertions: python -I -B replay.py NEW_DIRECTORY")
    check_package()
    dest = Path(sys.argv[1]).resolve()
    if dest.is_relative_to(ROOT) or dest.exists():
        raise SystemExit("Choose a new directory outside the package.")
    dest.mkdir()
    for name in INPUTS:
        original = ROOT / "verification" / name
        shutil.copyfile(original, dest / name)
        if (dest / name).read_bytes() != original.read_bytes():
            raise SystemExit("Copy mismatch: " + name)
    expected = (ROOT / "RESULTS.txt").read_text("ascii").strip().split("\n\n")
    with (dest / "run.txt").open("x", encoding="utf-8", newline="\n") as log:
        for command, reference in zip(STEPS, expected, strict=True):
            label = "$ python -I -B " + command
            print(label, flush=True)
            result = subprocess.run([sys.executable, "-I", "-B", *command.split()],
                                    cwd=dest, stdout=subprocess.PIPE, text=True)
            block = f"{label}\n{result.stdout}exit {result.returncode}"
            print(block, file=log, end="\n\n", flush=True)
            if result.returncode or block != reference:
                raise SystemExit("Check failed or output differs. Inspect " + str(dest / "run.txt"))
    check_package()
    print("PASS: both replays match RESULTS.txt. Coverage and run.txt are in", dest)


if __name__ == "__main__":
    main()
