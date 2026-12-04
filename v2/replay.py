"""Replay the archived coverage on Windows without the original workspace."""

import argparse
import json
import os
from pathlib import Path, PureWindowsPath
import runpy
import subprocess
import sys

FOLLOWUP = "golomb14-followup-20261201"
PHASES = {
    "reversals17": (
        "audit_golomb_seventeen_reversals.py",
        "scope-127-global-seventeen-reversals-20261202.json", "--verify",
    ),
    "reversals18": (
        "audit_golomb_eighteen_reversals.py",
        "scope-127-global-eighteen-reversals-20261202.json",
        "scope-127-joint-seven-native-progress-complete-20261202.json",
        "scope-127-exact-seven-full-linear-replay-20261202.json", "--verify",
    ),
    "floor125": (
        "audit_golomb_strict125_complete.py",
        "coverage-125-global-complete-20261203.json",
        "strict125-complete-inputs-20261203.json",
        "coverage-125-final-two-overlap-second-20261203.json",
        "scope-125-101011010100-final-window-orders-checkpoint-latest-20261203.json",
        "scope-125-111111111011-portfolio-linear-21-orders-checkpoint-complete-20261203.json",
        "scope-125-last-overlap-native-plan-20261203.json",
        "native-125-last-overlap-208-orders-20261203", "--verify",
    ),
    "a": ("audit_golomb_A_final_closure.py",),
    "b": (
        "audit_golomb_top_band_strengthened_close.py",
        "scope-127-global-floor125-B-closed-by-joined-strengthening-20261203.json",
        "scope-127-top-band126-orders-20261203.json",
        "scope-127-top-band126-B-from-global-checkpoints-first-20261203.json",
        "scope-127-top-band126-cross-first-20261203.json",
        "scope-127-top-band126-combined-third-20261203.json",
        "scope-127-top-band126-combined-strengthened-first-20261203.json",
        "scope-127-top-band126-distance-windows-20261203.json",
        "scope-127-global-floor125-orders-20261203.json",
        "coverage-125-global-complete-20261203.json",
        "scope-127-top-band126-B-from-global-native-sixth-20261203.json",
        "native-127-top-band126-B-from-global-checkpoints-first-20261203",
        "scope-127-top-band126-B-joined-eighth-last-leaf-signs-first-20261203.json",
        "native-127-top-band126-B-joined-eighth-last-leaf-signs-first-20261203",
        "scope-127-top-band126-B-joined-eighth-last-leaf-native-final-20261203.json",
        "--verify", "--joined",
        "scope-127-top-band126-cross-branchB-orders-first-20261203.json",
        "scope-127-top-band126-cross-branchB-native-eighth-direct-20261203.json",
        "native-127-top-band126-cross-branchB-first-20261203",
        "scope-127-global-floor125-checkpoints-thirteenth-20261203.json",
        "native-127-from-global-floor125-20261203",
        "--current", "scope-127-top-band126-B-from-global-native-eighth-20261203.json",
        "--additional", "scope-127-top-band126-B-from-global-native-seventh-20261203.json",
        "scope-127-top-band126-B-joined-eighth-other-leaf-signs-first-20261203.json",
        "native-127-top-band126-B-joined-eighth-other-leaf-signs-first-20261203",
        "scope-127-top-band126-B-joined-eighth-other-leaf-native-final-20261203.json",
        "--lower-branch", "scope-126-global-floor125-B-joined-closure-overlay-second-20261203.json",
        "scope-126-global-floor125-cross-seventh-native-twenty-ninth-20261203.json",
        "scope-126-global-floor125-orders-20261203.json",
    ),
    "global": (
        "audit_golomb_127_global_closure.py",
        "coverage-127-global-complete-20261204.json",
        "scope-127-C15-55-refreshed-closure-final-20261204.json",
        "scope-127-C15-57-final-joined-remainder-second-20261204.json",
    ),
}


def map_prefix(name, source, target):
    """Replace a directory prefix, leaving relative path strings alone."""
    name = os.fsdecode(name)
    canonical = os.path.normcase(name)
    prefix = os.path.normcase(source)
    if canonical == prefix:
        return target
    if canonical.startswith(prefix + os.sep):
        return os.path.join(target, name.replace("/", os.sep)[len(prefix) + 1:])
    return name


def install_path_mapping(root, launcher):
    # The signed manifests store historical absolute paths. Preserve their bytes,
    # use the archived spellings in comparisons, and read the extracted copies.
    original_str = Path.__str__
    seed = (
        Path(root) / "work" / FOLLOWUP
        / "native-127-top-band126-C15-55-signed-window-first-20261203" / "seed.json"
    )
    saved = json.loads(seed.read_bytes())["seed"]["distance_windows"]
    legacy = str(PureWindowsPath(saved).parents[3])

    def physical(name):
        return map_prefix(name, legacy, root)

    def archived(path):
        return map_prefix(original_str(path), root, legacy)

    def filesystem(path):
        return physical(original_str(path))

    class ImportPaths(list):
        def insert(self, index, value):
            super().insert(index, physical(value))

        def append(self, value):
            super().append(physical(value))

    class ReplayPython(subprocess.Popen):
        def __init__(self, args, *rest, **kwargs):
            if isinstance(args, list) and args[0] == sys.executable:
                index = next(i for i, arg in enumerate(args) if str(arg).endswith(".py"))
                args = [sys.executable, "-B", launcher, root, "--script", physical(args[index]),
                        "--", *args[index + 1:]]
            super().__init__(args, *rest, **kwargs)

    def prohibit_original_reads(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            if os.path.normcase(os.path.abspath(os.fsdecode(args[0]))).startswith(
                os.path.normcase(legacy) + os.sep
            ):
                raise ValueError(f"attempt to open the original workspace: {args[0]}")

    if os.path.normcase(root) == os.path.normcase(legacy) or os.path.normcase(root).startswith(
        os.path.normcase(legacy) + os.sep
    ):
        raise ValueError("extract the archive outside the original working directory")
    Path.__str__ = archived
    Path.__fspath__ = filesystem
    sys.path = ImportPaths(physical(value) for value in sys.path)
    subprocess.Popen = ReplayPython
    sys.addaudithook(prohibit_original_reads)


def main():
    if os.name != "nt":
        raise SystemExit("The archived coverage replay requires Windows and Python 3.12.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="directory containing extracted work and noema folders")
    parser.add_argument("--phase", choices=(*PHASES, "all"), default="all")
    parser.add_argument("--script", help=argparse.SUPPRESS)
    options, extra = parser.parse_known_args()
    root = os.fspath(options.archive.resolve(strict=True))
    launcher = os.fspath(Path(__file__).resolve())
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    if options.phase == "all" and not options.script:
        for phase in PHASES:
            subprocess.run([sys.executable, "-B", launcher, root, "--phase", phase], check=True)
        return
    folder = Path(root) / "work" / FOLLOWUP
    os.chdir(folder)
    install_path_mapping(root, launcher)
    sys.path.insert(0, root)
    sys.path.insert(0, os.fspath(folder))
    if options.script:
        script = Path(options.script)
        arguments = extra[1:] if extra and extra[0] == "--" else extra
    elif extra:
        parser.error("unrecognized arguments")
    else:
        script, *arguments = PHASES[options.phase]
        script = folder / script
        for archive_input in arguments:
            if archive_input.startswith("coverage-127-global-complete") and not Path(archive_input).is_file():
                raise ValueError("the archived global certificate is missing")
    sys.argv = [os.fspath(script), *arguments]
    runpy.run_path(os.fspath(script), run_name="__main__")


if __name__ == "__main__":
    main()
