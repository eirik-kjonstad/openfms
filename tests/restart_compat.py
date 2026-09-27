"""Exercise old checkpoint sections and read/write/restart consistency."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


executable = Path(sys.argv[1]).resolve()
fixtures = Path(__file__).resolve().parent / "AIMS-RESTART"
control = (fixtures / "Control.dat").read_text()
initial = (fixtures / "Last_Bundle.txt.initial").read_text()


def run(directory, checkpoint, end_time):
    directory.mkdir()
    shutil.copy(fixtures / "Geometry.dat", directory)
    (directory / "Last_Bundle.txt").write_text(checkpoint)
    (directory / "Control.dat").write_text(
        re.sub(r"SimulationTime=31\.00", f"SimulationTime={end_time:.2f}", control)
    )
    # OpenFMS uses PWD when locating checkpoints.
    result = subprocess.run(
        [str(executable)],
        cwd=directory,
        env={**os.environ, "PWD": str(directory)},
        capture_output=True,
        text=True,
        check=False,
    )
    errors = directory / "errors.dat"
    if result.returncode or (errors.exists() and errors.stat().st_size):
        raise RuntimeError(
            result.stdout
            + result.stderr
            + (errors.read_text() if errors.exists() else "")
        )
    return (directory / "Last_Bundle.txt").read_text()


with tempfile.TemporaryDirectory(prefix="openfms-restart-") as work:
    root = Path(work)
    current = run(root / "current", initial, 31)
    # Old files emitted empty backend sections and a now-unused square matrix.
    legacy = re.sub(
        r"(# Overlap matrix\n[^\n]+\n)",
        r"\1 # TC Blob\n\n # MSPT2 Coeffs\n"
        + "  0.00000000E+00" * 4
        + "\n # Electronic Phases\n",
        initial,
    )
    assert legacy.count("# MSPT2 Coeffs") == initial.count("# Overlap matrix")
    assert run(root / "legacy", legacy, 31) == current
    assert "# MSPT2 Coeffs" not in current
    assert "# TC Blob" not in current
    # Reading newly written output must reproduce the same continuation as a
    # direct run. Compare numerical output to allow checkpoint rounding.
    run(root / "roundtrip", current, 32)
    run(root / "direct", initial, 32)
    for filename in ("E.dat", "N.dat", "Amp.1", "Amp.2"):
        expected = (root / "direct" / filename).read_text().splitlines()[-1].split()
        actual = (root / "roundtrip" / filename).read_text().splitlines()[-1].split()
        assert len(actual) == len(expected), filename
        assert all(abs(float(a) - float(b)) < 1e-8 for a, b in zip(actual, expected)), (
            filename
        )
print("Legacy checkpoint compatibility and restart round-trip passed")
