#!/usr/bin/env python3
"""
Standalone Zero-Dependency Verification Suite (`verify_all.py`)
for "Split-Weil Four-Curve Reduction, Mod-2 Stickelberger Torsion, and Klein-Plucker
First-Order Unobstructedness for the Open Degree-70 Fermat Fourfold Hodge Orbit"
(Moonz Li, ORCID: 0009-0000-6174-6349).

Executes all 8 deterministic algebraic-geometry verification suites and exports
`results/verification_certificates.json`.
"""

import json
from pathlib import Path
import re
import subprocess
import sys
import time


def main() -> None:
    t0 = time.time()
    root = Path(__file__).resolve().parent
    probes = sorted((root / "probes").glob("tcml_round_*.py"))
    assert len(probes) == 8, f"Expected 8 m=70 algebraic-geometry verification suites, found {len(probes)}"

    print("==========================================================================")
    print("Degree-70 Fermat Fourfold Split-Weil Hodge Verification (`verify_all.py`)")
    print("==========================================================================")

    suite_logs = []
    for idx, script in enumerate(probes, start=1):
        st = time.time()
        proc = subprocess.run(
            [sys.executable, str(script)],
            cwd=str(root),
            capture_output=True,
            text=True,
            check=False,
        )
        dt = time.time() - st
        if proc.returncode != 0:
            print(f"[FAIL] {script.name} exited with code {proc.returncode}:\n{proc.stdout}\n{proc.stderr}")
            sys.exit(proc.returncode)
        last_line = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()][-1]
        print(f"  [{idx:02d}/08] ({dt*1000:6.2f} ms) {last_line}")
        suite_logs.append({"suite": script.name, "elapsed_ms": round(dt * 1000.0, 2), "summary": last_line})

    # Static zero-`sorry` audit of `lean4/Fermat70SplitWeilCore.lean`:
    lean_path = root / "lean4" / "Fermat70SplitWeilCore.lean"
    lean_src = lean_path.read_text(encoding="utf-8")
    no_block = re.sub(r"/-.*?-/", "", lean_src, flags=re.DOTALL)
    clean_code = "\n".join(ln.split("--")[0] for ln in no_block.splitlines())
    for forbidden in ("sorry", "admit", "axiom "):
        assert forbidden not in clean_code, f"Forbidden token `{forbidden}` in {lean_path}"

    total_dt = round(time.time() - t0, 4)
    results_dir = root / "results"
    results_dir.mkdir(exist_ok=True)
    cert = {
        "repository": "moonzff/fermat70-split-weil-hodge",
        "author": "Moonz Li (ORCID: 0009-0000-6174-6349)",
        "total_elapsed_seconds": total_dt,
        "suites_passed": len(probes),
        "lean4_module": "lean4/Fermat70SplitWeilCore.lean",
        "lean4_zero_sorry_verified": True,
        "suite_logs": suite_logs,
    }
    (results_dir / "verification_certificates.json").write_text(
        json.dumps(cert, indent=2) + "\n", encoding="utf-8"
    )

    print("--------------------------------------------------------------------------")
    print(f"ALL 8 ALGEBRAIC-GEOMETRY SUITES & LEAN 4 AUDIT PASSED IN {total_dt:.3f}s.")
    print("==========================================================================")


if __name__ == "__main__":
    main()
