#!/usr/bin/env python3
"""Collect exact code, binary, environment, and input-parameter provenance for DEMGen + Kratos runs."""

from datetime import datetime, timezone
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path


DEMGEN_REPO = Path("/Users/guillermocasasgonzalez/repos/DEMGen")
KRATOS_REPO = Path("/Users/guillermocasasgonzalez/repos/Kratos")
KRATOS_LIBS = [
    KRATOS_REPO / "bin" / "Release" / "libs" / "libKratosCore.dylib",
    KRATOS_REPO / "bin" / "Release" / "libs" / "libKratosDEMCore.dylib",
    KRATOS_REPO / "bin" / "Release" / "libs" / "KratosDEMApplication.so",
]


def sha256_file(path: Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_info(repo: Path, pathspec: list[str] | None = None) -> dict:
    def _run(args: list[str]) -> str:
        res = subprocess.run(
            ["git", "-C", str(repo), *args],
            capture_output=True,
            text=True,
            check=False,
        )
        return res.stdout.strip()

    commit = _run(["rev-parse", "HEAD"])
    branch = _run(["rev-parse", "--abbrev-ref", "HEAD"])
    status_cmd = ["status", "--porcelain", "-uno"]
    if pathspec:
        status_cmd.extend(["--", *pathspec])
    dirty_lines = [ln for ln in _run(status_cmd).splitlines() if ln.strip()]
    return {
        "repo_path": str(repo),
        "branch": branch,
        "commit": commit,
        "dirty_tracked": bool(dirty_lines),
        "modified_tracked_files": dirty_lines,
    }


def collect_provenance(case_or_packing_dir: Path) -> dict:
    case_or_packing_dir = case_or_packing_dir.resolve()
    # Locate the packing root containing ParametersDEMGen.json if called from generated_cases/case_1
    packing_root = case_or_packing_dir
    if not (packing_root / "ParametersDEMGen.json").is_file():
        for parent in case_or_packing_dir.parents:
            if (parent / "ParametersDEMGen.json").is_file():
                packing_root = parent
                break

    inputs = {}
    for fname in ("ParametersDEMGen.json", "ProjectParametersDEM.json", "MaterialsDEM.json"):
        fpath = case_or_packing_dir / fname
        if not fpath.is_file():
            fpath = packing_root / fname
        if fpath.is_file():
            inputs[fname] = {
                "path": str(fpath),
                "sha256": sha256_file(fpath),
                "content": json.loads(fpath.read_text()),
            }

    return {
        "recorded_at_utc": datetime.now(timezone.utc).isoformat(),
        "packing_root": str(packing_root),
        "case_dir": str(case_or_packing_dir),
        "demgen_git": git_info(DEMGEN_REPO),
        "kratos_git": git_info(KRATOS_REPO, ["kratos/containers", "applications/DEMApplication", "scripts/configure_dem.sh"]),
        "kratos_binaries": {p.name: sha256_file(p) for p in KRATOS_LIBS},
        "environment": {
            "python_executable": sys.executable,
            "python_version": sys.version,
            "platform": platform.platform(),
            "machine": platform.machine(),
            "processor": platform.processor(),
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
        "inputs": inputs,
    }


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    out = collect_provenance(target)
    out_file = target / "provenance.json"
    out_file.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_file}")
