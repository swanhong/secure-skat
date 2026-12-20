#!/usr/bin/env python3

import argparse
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from time import monotonic

from config import analysis_passes, load_party_config


REFERENCE_COLUMNS = [
    "gene_index",
    "gene_id",
    "phenotype_index",
    "burden_p",
    "burden_direction",
    "skat_davies_p",
    "skat_davies_converged",
    "skat_liu_p",
]

ENGINES = {
    "r": ("R::SKAT", "Rscript", "r_skat/compute_reference.R"),
    "python": (
        "Python",
        sys.executable,
        "python_skat/compute_reference.py",
    ),
}

OUTPUT_COLUMNS = [
    "chromosome",
    "gene_index",
    "gene_id",
    "phenotype_index",
    "phenotype_name",
    "r_burden_p",
    "r_burden_direction",
    "r_skat_davies_p",
    "r_skat_davies_converged",
    "r_skat_liu_p",
]


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(
            output,
            fieldnames=OUTPUT_COLUMNS,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def run_chromosome_reference(
    run_dir_a: Path,
    run_dir_b: Path,
    reference_root: Path,
    engine_name: str,
    launcher: str,
    script: Path,
    group: tuple[str, float, str, int],
    chromosome: int,
    phenotype_names: list[str],
    environment: dict[str, str],
    local: bool = False,
) -> list[dict[str, str]]:
    ancestry, threshold, label, min_mac = group
    print(
        f"Running {engine_name} reference for {label} "
        f"chromosome {chromosome}",
        flush=True,
    )

    relative = Path("prepared") / ("local" if local else "") / ancestry / f"chr{chromosome}"
    command = [launcher, str(script), str(run_dir_a / relative)]
    command += ["--local"] if local else [str(run_dir_b / relative)]
    command += ["--global-max-maf", repr(threshold), "--min-mac", str(min_mac)]
    completed = subprocess.run(
        command,
        check=True,
        stdout=subprocess.PIPE,
        text=True,
        env=environment,
    )

    reader = csv.DictReader(
        completed.stdout.splitlines(),
        delimiter="\t",
    )
    if reader.fieldnames != REFERENCE_COLUMNS:
        raise ValueError(
            f"unexpected reference output columns: {reader.fieldnames}"
        )

    chromosome_rows: list[dict[str, str]] = []
    for row in reader:
        phenotype_index = int(row["phenotype_index"])
        if not 0 <= phenotype_index < len(phenotype_names):
            raise ValueError(
                f"invalid phenotype index {phenotype_index}"
            )

        chromosome_rows.append(
            {
                "chromosome": str(chromosome),
                "gene_index": row["gene_index"],
                "gene_id": row["gene_id"],
                "phenotype_index": row["phenotype_index"],
                "phenotype_name": phenotype_names[phenotype_index],
                "r_burden_p": row["burden_p"],
                "r_burden_direction": row["burden_direction"],
                "r_skat_davies_p": row["skat_davies_p"],
                "r_skat_davies_converged":
                    row["skat_davies_converged"],
                "r_skat_liu_p": row["skat_liu_p"],
            }
        )

    reference_dir = reference_root / label
    reference_dir.mkdir(parents=True, exist_ok=True)
    write_csv(
        reference_dir / f"chr{chromosome}.csv",
        chromosome_rows,
    )
    return chromosome_rows


def worker_settings(engine: str, task_count: int) -> tuple[int, int]:
    cpu_count = os.cpu_count() or 1
    default_workers = min(16, cpu_count)
    workers = min(
        int(os.environ.get("REFERENCE_WORKERS", default_workers)),
        task_count,
        cpu_count,
    )
    blas_threads = int(
        os.environ.get("REFERENCE_BLAS_THREADS", 1)
    )
    workers = min(workers, max(1, cpu_count // blas_threads))
    return workers, blas_threads


def run_reference(config_path: Path, engine: str = "r", config_b: Path | None = None, *, local: bool = False) -> None:
    if local and config_b is not None:
        raise ValueError("local analysis accepts one site config only")
    config = load_party_config(config_path)

    run_dir_a = Path(config["run_dir"])
    run_dir_b = run_dir_a
    if config_b is not None:
        b = load_party_config(config_b, party_id=2)
        for name in ("chromosomes", "ancestries", "phenotype_columns", "global_max_maf", "min_mac"):
            if config[name] != b[name]:
                raise ValueError(f"A and B {name} must match")
        # Prepared columns are positional; source names can differ between sites.
        if len(config["covariate_columns"]) != len(b["covariate_columns"]):
            raise ValueError("A and B covariate counts must match")
        run_dir_b = Path(b["run_dir"])

    reference_roots = list(dict.fromkeys(
        directory.resolve() / ("local" if local else "reference") for directory in (run_dir_a, run_dir_b)
    ))
    reference_root = reference_roots[0]
    for root in reference_roots:
        root.mkdir(parents=True, exist_ok=True)
        (root / "_SUCCESS").unlink(missing_ok=True)

    engine_name, launcher, script_name = ENGINES[engine]
    script = Path(__file__).resolve().parent / script_name
    groups = analysis_passes(config)
    tasks = [
        (group, chromosome)
        for group in groups
        for chromosome in config["chromosomes"]
    ]

    worker_count, blas_threads = worker_settings(engine, len(tasks))
    environment = os.environ.copy()
    for variable in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        environment[variable] = str(blas_threads)

    print(
        f"Running {len(tasks)} {engine_name} reference tasks with "
        f"{worker_count} workers and {blas_threads} BLAS threads per worker"
    )

    reference_started_at = monotonic()
    with ThreadPoolExecutor(max_workers=worker_count) as executor:
        future_tasks = {
            executor.submit(
                run_chromosome_reference,
                run_dir_a,
                run_dir_b,
                reference_root,
                engine_name,
                launcher,
                script,
                group,
                chromosome,
                config["phenotype_columns"],
                environment,
                local,
            ): (group, chromosome)
            for group, chromosome in tasks
        }
        task_rows = {}
        for completed_count, future in enumerate(
            as_completed(future_tasks),
            start=1,
        ):
            task = future_tasks[future]
            task_rows[task] = future.result()
            remaining_count = len(tasks) - completed_count
            elapsed_minutes = (
                monotonic() - reference_started_at
            ) / 60
            print(
                f"Reference progress: {completed_count} done / "
                f"{remaining_count} remaining "
                f"({elapsed_minutes:.1f} min elapsed)",
                flush=True,
            )

    rows_by_group = {group: [] for group in groups}
    for group, chromosome in tasks:
        rows_by_group[group].extend(task_rows[(group, chromosome)])

    for root in reference_roots:
        for group, ancestry_rows in rows_by_group.items():
            directory = root / group[2]
            directory.mkdir(parents=True, exist_ok=True)
            if root != reference_root:
                for chromosome in config["chromosomes"]:
                    write_csv(directory / f"chr{chromosome}.csv", task_rows[(group, chromosome)])
            output_path = directory / ("all_local_results.csv" if local else "all_r_results.csv")
            write_csv(output_path, ancestry_rows)
            print(f"Wrote {engine_name} reference results to", output_path)

    for root in reference_roots:
        (root / "_SUCCESS").touch()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config",
        default="config/1kg",
        help="configuration directory",
    )
    parser.add_argument(
        "--engine",
        choices=ENGINES,
        default="r",
        help="reference engine (default: r)",
    )
    parser.add_argument("--config-b", help="B configuration directory; defaults to the same inputs as --config")
    parser.add_argument("--mode", choices=("joint", "local"), default="joint",
                        help="analyze joint prepared inputs or one independent local input")
    args = parser.parse_args()

    run_reference(Path(args.config), args.engine, Path(args.config_b) if args.config_b else None,
                  local=args.mode == "local")


if __name__ == "__main__":
    main()
