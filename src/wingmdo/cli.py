"""Command line of the project: ``wing-mdo experiments | figures | report | summary``."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from wingmdo import experiments


def run_experiments(workers: int) -> None:
    start = time.time()
    experiments.write("reference", experiments.reference())
    experiments.write("validation", experiments.validation())
    print(f"reference and validation written ({time.time() - start:.0f} s)")
    for name, payload in experiments.optimisations(workers).items():
        experiments.write(name, payload)
    print(f"optimisations written ({time.time() - start:.0f} s)")


def summary() -> None:
    from wingmdo import report

    print(report.summary_text())


def main() -> None:
    parser = argparse.ArgumentParser(prog="wing-mdo", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("experiments", help="run every experiment and write results/")
    run.add_argument("--workers", type=int, default=14, help="optimisations to run in parallel")
    draw = commands.add_parser("figures", help="draw the figures from results/")
    draw.add_argument(
        "--output", type=Path, default=None, help="folder for the images (default: figures/)"
    )
    report = commands.add_parser("report", help="write the tables of results/ into the README")
    report.add_argument(
        "--check", action="store_true", help="only check that the README is up to date"
    )
    commands.add_parser("summary", help="print the reference and the optimised designs")
    arguments = parser.parse_args()

    if arguments.command == "experiments":
        run_experiments(arguments.workers)
    elif arguments.command == "figures":
        from wingmdo import figures

        for path in figures.draw_all(arguments.output or figures.FIGURES):
            print(path)
    elif arguments.command == "report":
        from wingmdo import report as readme

        if arguments.check:
            readme.check_readme()
        else:
            readme.update_readme()
    else:
        summary()


if __name__ == "__main__":
    main()
