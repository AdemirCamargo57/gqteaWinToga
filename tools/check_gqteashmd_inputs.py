"""Dev-time check of the gqteashmd Input Builder against the real gqteashmd (never run by the suite).

Run from venv/src on Windows, with WSL and gqteashmd 0.4.0 installed:

    ..\\Scripts\\python.exe tools\\check_gqteashmd_inputs.py --distro OracleLinux_9_5 \\
        --command "source ~/miniforge3/etc/profile.d/conda.sh && conda activate ~/release_check/0.4.0/env && gqteashmd" \\
        [--runs]

Writes every shape of tests/gqteashmd_shapes.py into /tmp/gqteashmd_check/<name>/ in the
distribution (WSL's own filesystem) and runs `gqteashmd validate` on it:
  - valid:   every SHAPE must pass the builder's checks and gqteashmd's;
  - invalid: every NEGATIVE must be refused by both, each naming the same fragment;
  - runs (--runs): the RUNS go through `gqteashmd run` in ~/gqteashmd-check/<name> (exit 0).
Prints one line per file and the number of failures (exit status 1 if any).
"""
import argparse
import shlex
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE), str(HERE / "tests")]

import gqteashmdInput as gi  # noqa: E402
import gqteashmd_shapes as shapes  # noqa: E402

NO_MACHINE = (None, None)


def write_raw(spec, folder: Path, name: str) -> Path:
    """Write past the builder's checks (for the negatives)."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{name}.xyz").write_text(gi.xyz_text(spec.molecule, name), encoding="utf-8",
                                        newline="\n")
    path = folder / f"{name}.toml"
    path.write_text(gi.toml_text(spec, name), encoding="utf-8", newline="\n")
    return path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--distro", required=True)
    parser.add_argument("--command", required=True)
    parser.add_argument("--runs", action="store_true")
    args = parser.parse_args(argv)
    root = Path(rf"\\wsl.localhost\{args.distro}\tmp\gqteashmd_check")
    failures = 0
    for name, spec in shapes.SHAPES.items():
        folder = root / name
        folder.mkdir(parents=True, exist_ok=True)
        checked = gi.check(spec, machine=NO_MACHINE)
        path = gi.write_files(spec, folder, name)[0]
        result = gi.run_validate(args.distro, args.command, path)
        good = checked.ok and result.ok
        failures += not good
        print(f"valid    {name:28s} builder {'ok' if checked.ok else checked.errors} | gqteashmd "
              f"exit {result.exit_code}{'' if result.ok else ': ' + result.text}")
    for name, spec, fragment in shapes.NEGATIVES:
        ours = [e for e in gi.check(spec, machine=NO_MACHINE).errors if fragment in e]
        path = write_raw(spec, root / f"neg_{name}", name)
        result = gi.run_validate(args.distro, args.command, path)
        theirs = result.exit_code == 2 and fragment in result.text
        failures += not (ours and theirs)
        print(f"invalid  {name:28s} builder {'refuses' if ours else 'MISSES'} | gqteashmd exit "
              f"{result.exit_code}, {'names' if fragment in result.text else 'does NOT name'} "
              f"{fragment!r}")
        if not theirs:
            print("         " + result.text.replace("\n", "\n         "))
    if args.runs:
        for name, spec in shapes.RUNS.items():
            folder = root / name
            folder.mkdir(parents=True, exist_ok=True)
            path = gi.write_files(spec, folder, name)[0]
            project = spec.value("project.directory")
            command = (f"rm -rf -- {project} && {args.command} run "
                       f"{shlex.quote(gi.linux_path(path))}")
            done = subprocess.run(["wsl", "-d", args.distro, "--", "bash", "-lc", command],
                                  capture_output=True, timeout=3600)
            failures += done.returncode != 0
            tail = (done.stdout + done.stderr).decode("utf-8", errors="replace").strip().splitlines()
            print(f"run      {name:28s} exit {done.returncode}")
            for line in tail[-6:]:
                print("         " + line)
    print(f"{failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
