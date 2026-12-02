#!/usr/bin/env python3
"""Resumable parallel ensemble runner for DEMGen (strictly bounded CPU threads)."""

import argparse
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path


KRATOS_PYTHON = "/Users/guillermocasasgonzalez/repos/Kratos/.venv/bin/python3"
KRATOS_RELEASE = "/Users/guillermocasasgonzalez/repos/Kratos/bin/Release"
DEMGEN_ROOT = Path("/Users/guillermocasasgonzalez/repos/DEMGen")
DEMGEN_MAIN = DEMGEN_ROOT / "src" / "DEMGen_framework_main.py"


def is_packing_complete(run_dir: Path) -> bool:
    summary_file = run_dir / "generated_cases" / "case_1" / "run_summary.json"
    npz_file = run_dir / "generated_cases" / "case_1" / "accepted_state.npz"
    mcn_file = (
        run_dir
        / "generated_cases"
        / "case_1"
        / "packing_characterization"
        / "packing_properties_mcn_global.txt"
    )
    if not (summary_file.is_file() and npz_file.is_file() and mcn_file.is_file()):
        return False
    try:
        data = json.loads(summary_file.read_text())
        return data.get("status") in ("accepted", "fallback_region_a", "fallback_region_b")
    except Exception:
        return False


def run_single_packing(run_dir: Path, template_dir: Path, omp_threads: int) -> dict:
    if is_packing_complete(run_dir):
        summary = json.loads((run_dir / "generated_cases" / "case_1" / "run_summary.json").read_text())
        return {"packing": run_dir.name, "skipped": True, **summary}

    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)

    for fname in ("MaterialsDEM.json", "ParametersDEMGen.json", "ProjectParametersDEM.json"):
        shutil.copy2(template_dir / fname, run_dir / fname)

    env = os.environ.copy()
    env["PATH"] = f"/Users/guillermocasasgonzalez/repos/Kratos/.venv/bin:{env.get('PATH', '')}"
    env["PYTHONPATH"] = f"{KRATOS_RELEASE}:{env.get('PYTHONPATH', '')}"
    env["OMP_NUM_THREADS"] = str(omp_threads)

    log_path = run_dir / "worker.log"
    t0 = time.perf_counter()
    with open(log_path, "w") as log_f:
        proc = subprocess.run(
            [KRATOS_PYTHON, str(DEMGEN_MAIN), str(run_dir / "ParametersDEMGen.json")],
            cwd=str(DEMGEN_ROOT),
            env=env,
            stdout=log_f,
            stderr=subprocess.STDOUT,
            check=False,
        )
    wall = time.perf_counter() - t0

    summary_path = run_dir / "generated_cases" / "case_1" / "run_summary.json"
    if proc.returncode != 0 or not summary_path.is_file():
        return {
            "packing": run_dir.name,
            "skipped": False,
            "status": f"error_rc_{proc.returncode}",
            "wall_time_sec": wall,
        }

    # Remove bulky intermediate VTK/GiD post folders if desired? Keep show_packing & characterization,
    # remove redundant root inletPG_Post_Files to save disk space across 50+21 packings.
    for junk in ("inletPG_Post_Files", "inletPG_Post_VTK_Files"):
        jp = run_dir / "generated_cases" / "case_1" / junk
        if jp.is_dir():
            shutil.rmtree(jp, ignore_errors=True)

    summary = json.loads(summary_path.read_text())
    return {"packing": run_dir.name, "skipped": False, **summary}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign-dir", type=Path, required=True)
    parser.add_argument("--template-dir", type=Path, required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--omp-threads", type=int, default=1)
    args = parser.parse_args()

    max_threads = os.cpu_count() or 12
    total_threads = args.workers * args.omp_threads
    if total_threads > max_threads:
        raise ValueError(f"Refusing to exceed {max_threads}-thread cap: workers={args.workers} * omp={args.omp_threads} = {total_threads}")

    args.campaign_dir.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(DEMGEN_ROOT / "src" / "utilities"))
    import provenance_utils
    manifest_path = args.campaign_dir / "campaign_manifest.json"
    manifest_data = {
        "campaign_dir": str(args.campaign_dir.resolve()),
        "template_dir": str(args.template_dir.resolve()),
        "count": args.count,
        "workers": args.workers,
        "omp_threads": args.omp_threads,
        "template_provenance": provenance_utils.collect_provenance(args.template_dir),
    }
    manifest_path.write_text(json.dumps(manifest_data, indent=2) + "\n")
    progress_log = args.campaign_dir / "campaign_progress.jsonl"

    run_dirs = [args.campaign_dir / f"packing_{i:03d}" for i in range(1, args.count + 1)]
    print(
        f"Starting campaign in {args.campaign_dir}: {args.count} packings, "
        f"{args.workers} workers x OMP={args.omp_threads} ({total_threads} threads total)",
        flush=True,
    )

    completed = 0
    t_start = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        fut_to_dir = {
            pool.submit(run_single_packing, rd, args.template_dir, args.omp_threads): rd
            for rd in run_dirs
        }
        for fut in concurrent.futures.as_completed(fut_to_dir):
            res = fut.result()
            completed += 1
            elapsed_h = (time.perf_counter() - t_start) / 3600.0
            with open(progress_log, "a") as pf:
                pf.write(json.dumps(res) + "\n")
            print(
                f"[{completed:03d}/{args.count:03d}] {res['packing']} status={res.get('status')} "
                f"skipped={res.get('skipped')} alpha={res.get('alpha_cell', 0.0):.6f} "
                f"p={res.get('mean_stress', 0.0):.2f} Z={res.get('mcn_global', 0.0):.4f} "
                f"k={res.get('phase_b_cycles', -1)} wall={res.get('wall_time_sec', 0.0)/60.0:.1f}m "
                f"(campaign elapsed {elapsed_h:.2f}h)",
                flush=True,
            )


if __name__ == "__main__":
    main()
