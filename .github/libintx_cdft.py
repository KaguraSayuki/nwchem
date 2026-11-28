"""Compare backends on the final constrained task, with fresh fragment guesses."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root = Path("QA/tests/cdft_jarv1")
deck = (root / "cdft_jarv1.nw").read_text()


def result(text):
    section = text.rsplit("CDFT final multipliers", 1)[1]
    energy = float(re.search(r"Total DFT energy\s*=\s*([-+.0-9]+)", section)[1])
    v = list(map(float, re.findall(r"^\s*\d+\s+([-+]?\d+\.\d+)\s*$",
                                   section.split("Total DFT energy")[0], re.M)))
    assert len(v) == 4
    return energy, [v[0]-v[2], v[1]-v[3]]


target, reference = result((root / "cdft_jarv1.out").read_text())


def measure(ranks, backend, verify=False):
    source = deck
    if backend == "libintx":
        flag = "true" if verify else "false"
        source = source.replace("set dft:cdft_maxiter",
                                f"set dft:libintx true\nset dft:libintx_verify {flag}\nset dft:cdft_maxiter")
    with tempfile.TemporaryDirectory() as scratch:
        Path(scratch, "test.nw").write_text(source)
        cmd = ["mpirun", "-np", str(ranks+1), os.environ["NWCHEM_EXECUTABLE"], "test.nw"]
        run = subprocess.run(cmd, cwd=scratch, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode or "CDFT final multipliers" not in run.stdout:
        raise RuntimeError(run.stdout[-9000:])
    energy, differences = result(run.stdout)
    assert abs(energy-target) < 1e-6, energy
    assert max(abs(a-b) for a,b in zip(differences, reference)) < 1e-4, differences
    blocks = re.findall(r"LibintX quartets / screened:\s+(\d+)\s+(\d+)", run.stdout)
    used = sum(int(row[0]) for row in blocks)
    total = sum(int(row[1]) for row in blocks)
    assert bool(used) == (backend == "libintx"), (used, total)
    wall = float(re.findall(r"Task\s+times.*?wall:\s*([.0-9]+)s", run.stdout)[-1])
    print("RESULT", json.dumps(dict(ranks=ranks, backend=backend, verify=verify, wall=wall, energy=energy,
          multipliers=differences, libintx_quartets=used, screened_quartets=total)), flush=True)


for ranks in (1, 2):
    if "--benchmark" in sys.argv:
        # Warm the executable and verify the native reference outside the timings.
        measure(ranks, "libintx", verify=True)
        for backend in ("native", "libintx", "libintx", "native"):
            measure(ranks, backend)
    else:
        measure(ranks, "native")
        measure(ranks, "libintx", verify=True)
