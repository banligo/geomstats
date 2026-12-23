"""Generate all result files of this folder.

    python generate_all.py            write the files
    python generate_all.py --check    compare a new run with the files that are here

Only the scripts are copied to an empty temporary folder and run there, so that
no existing result is read. RESULTS lists the files that they write. All other
files of this folder are programs and documentation.

Requires the Wolfram Language (the files were made with version 14.1), numpy,
scipy, mpmath, and latexmk. If wolframscript is not on the path, give its
location in the environment variable WOLFRAMSCRIPT.
"""

import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
WOLFRAMSCRIPT = (os.environ.get("WOLFRAMSCRIPT") or shutil.which("wolframscript")
                 or "/Applications/Wolfram.app/Contents/MacOS/wolframscript")
SCRIPTS = ["GeomStatO4.wl", "geomstat_o4.py", "derivation/derive_data.wls", "derivation/make_formulas.py",
           "derivation/make_reference.wls", "derivation/make_notebook.wls", "tests/test_lognormal.py"]
TABLES = ["angular_polynomials", "coefficients_2d", "coefficients_3d", "cumulants", "radial_factors", "shape_kernels"]
RESULTS = [f"data/{name}.{suffix}" for name in TABLES for suffix in ("csv", "wl")] + [
    "data/cumulant_reductions.csv", "examples/example.nb", "examples/lognormal_2d.csv", "examples/lognormal_3d.csv",
    "formulas/formulas.pdf", "formulas/formulas.tex", "tests/reference_values.csv"]
VERSION_DEPENDENT = {"examples/example.nb", "formulas/formulas.pdf"}  # on Mathematica and TeX

FIRST = [[WOLFRAMSCRIPT, "-file", "derivation/derive_data.wls"]]
PARALLEL = [
    [[sys.executable, "derivation/make_formulas.py"],
     ["latexmk", "-pdf", "-cd", "-interaction=nonstopmode", "-halt-on-error", "formulas/formulas.tex"]],
    [[sys.executable, "tests/test_lognormal.py", "--parameters", "0.3", "0.6"],
     [WOLFRAMSCRIPT, "-file", "derivation/make_reference.wls"],
     [WOLFRAMSCRIPT, "-file", "derivation/make_notebook.wls"]],
]


def run(commands, folder):
    for command in commands:
        start = time.time()
        done = subprocess.run(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        text = " ".join([Path(command[0]).name, *command[1:]])
        if done.returncode:
            raise RuntimeError(f"{text}\n{done.stdout[-3000:]}")
        print(f"{time.time() - start:5.0f} s  {text}", flush=True)


def generate(folder):
    for name in SCRIPTS:
        (folder / name).parent.mkdir(exist_ok=True)
        shutil.copy(HERE / name, folder / name)
    run(FIRST, folder)
    with ThreadPoolExecutor() as pool:
        list(pool.map(lambda commands: run(commands, folder), PARALLEL))
    missing = [name for name in RESULTS if not (folder / name).is_file()]
    if missing:
        raise RuntimeError(f"not written: {missing}")


def checksums(folder):
    return [f"{hashlib.sha256((folder / name).read_bytes()).hexdigest()}  {name}" for name in sorted(RESULTS)]


def main():
    check = sys.argv[1:] == ["--check"]
    if sys.argv[1:] and not check:
        sys.exit(__doc__)
    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        generate(folder)
        if not check:
            for name in RESULTS:
                (HERE / name).parent.mkdir(exist_ok=True)
                shutil.copy(folder / name, HERE / name)
            (HERE / "SHA256SUMS.txt").write_text("\n".join(checksums(HERE)) + "\n")
            print(f"{len(RESULTS)} files and SHA256SUMS.txt written")
            return 0
        different = [name for name in RESULTS
                     if not (HERE / name).is_file() or (folder / name).read_bytes() != (HERE / name).read_bytes()]
    print(f"{len(RESULTS) - len(different)} of {len(RESULTS)} files identical")
    for name in different:
        print(f"different: {name}" + (" (depends on the version of Mathematica or TeX)" if name in VERSION_DEPENDENT else ""))
    changed = set(checksums(HERE)) ^ set((HERE / "SHA256SUMS.txt").read_text().splitlines())
    print("SHA256SUMS.txt agrees with the files" if not changed else
          f"SHA256SUMS.txt does not agree with {', '.join(sorted({line.split()[-1] for line in changed}))}")
    good = not changed and set(different) <= VERSION_DEPENDENT
    print("PASSED" if good else "FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
