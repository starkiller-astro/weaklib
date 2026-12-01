#!/usr/bin/env python3
"""Build the CPU table producer and direct physics validation interface."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
WEAKLIB = HERE.parents[2]

def build(destination, compiler=None, hdf5=None, checked=False, openmp=False):
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    compiler = shlex.split(compiler or os.environ.get("FC", "gfortran"))
    prefix = Path(hdf5 or os.environ.get("HDF5_DIR", "/usr/local/opt/hdf5"))
    g = WEAKLIB / "Distributions/OpacitySource/GeneralScatteringKernel"
    r = WEAKLIB / "Distributions/OpacitySource/ReducedTables"
    sources = [
        WEAKLIB / "Distributions/Library/wlKindModule.f90",
        WEAKLIB / "Distributions/Library/wlInterpolationModule.f90",
        WEAKLIB / "Distributions/EOSSource/BaryonsPlusLeptons/wlEosConstantsModule.F90",
        g / "wlPolylogModule.F90", g / "wlFukushimaFermiDiracIntegralsModule.F90",
        g / "wlGeneralLeptonScatteringModule.F90",
        WEAKLIB / "Distributions/OpacitySource/OpacitySourceGSI/wlSemiLeptonicPhysicsModule2D.F90",
        WEAKLIB / "Distributions/OpacitySource/OpacitySourceGSI/wlSemiLeptonicOpacityModule2D.F90",
        WEAKLIB / "Distributions/OpacitySource/OpacitySourceGSI/wlSemiLeptonicOpacityIntegrationModule2D.F90",
        WEAKLIB / "Distributions/Library/wlInterpolationUtilitiesModule.F90",
        r / "wlLeptonicTableSourceModule.F90", r / "wlLeptonicOpacityTableModule.F90",
        g / "wlGeneralLeptonScatteringModuleThornadoInterface.F90",
        HERE / "wlReducedOpacityTableGenerationModule.F90",
        HERE / "wlReducedOpacityTableCInterface.F90",
    ]
    flags = ["-cpp", "-O3", "-fPIC", "-shared", "-ffree-line-length-none",
             "-fno-fast-math", "-fprotect-parens", "-ffp-contract=off"]
    if openmp:flags += ["-fopenmp"]
    if checked:
        flags += ["-fcheck=all,no-array-temps", "-fbacktrace", "-Wall", "-Wextra", "-Wno-compare-reals"]
    library = destination / "libReducedOpacityTables.so"
    command = compiler + flags + ["-I" + str(prefix / "include")]
    command += [str(p) for p in sources]
    command += ["-L" + str(prefix / "lib"), "-Wl,-rpath," + str(prefix / "lib"),
                "-lhdf5_fortran", "-lhdf5", "-o", str(library)]
    result = subprocess.run(command, cwd=destination, text=True, capture_output=True)
    (destination / "compile.log").write_text(result.stdout + result.stderr)
    (destination / "manifest.json").write_text(json.dumps({
        "command": command,
        "sources": {str(p.relative_to(WEAKLIB)): hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in sources},
    }, indent=2))
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    return library

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--build-dir", required=True)
    p.add_argument("--fc")
    p.add_argument("--hdf5")
    p.add_argument("--checked", action="store_true")
    p.add_argument("--openmp",action="store_true")
    args = p.parse_args()
    print(build(args.build_dir, args.fc, args.hdf5, args.checked,args.openmp))
