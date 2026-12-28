"""Run the original OSTRA-017 reproducer with the merged PySCF adapter."""
import hashlib
import importlib.util
import platform
import runpy
import sys
from pathlib import Path

import numpy as np
import pyscf
from pyscf import dft, gto

source = Path(sys.argv[1])
blob = source.read_bytes()
digest = hashlib.sha1(b"blob %d\0" % len(blob) + blob).hexdigest()
if digest != "1c3bec7c9fcb1878396a6b610dc2104169b65c1e":
    raise ValueError("Expected pyscf/dft/xcfun.py from abfa3258")
spec = importlib.util.spec_from_file_location("merged_xcfun", source)
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)
dft.xcfun = adapter
print(platform.system(), platform.machine(), platform.python_version())
print("PySCF", pyscf.__version__, "NumPy", np.__version__, "XCFun", adapter.__version__)
print("libxc", dft.libxc.__version__)
print("xcfun.py Git blob", digest)

repro = Path(__file__).resolve().parents[2] / "repro" / "vv10_seg.py"
for name in ("wb97m_v", "b97m_v"):
    sys.argv = [str(repro), name, "xcfun"]
    try:
        runpy.run_path(str(repro), run_name="__main__")
    except NotImplementedError as exc:
        if "VV10" not in str(exc):
            raise
        print(name, type(exc).__name__, str(exc))
    else:
        raise AssertionError(f"Expected explicit rejection of {name}")

mol = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="sto-3g", verbose=0)
energies = []
for backend in (adapter, dft.libxc):
    mf = dft.RKS(mol)
    mf.xc, mf.nlc = "b3lyp", "vv10"
    mf._numint.libxc = backend
    energy = mf.kernel()
    if not mf.converged or not np.isfinite(energy):
        raise AssertionError("Invalid control calculation")
    energies.append(energy)
    print(backend.__name__, "B3LYP + mf.nlc VV10", format(energy, ".15f"), "Eh")
np.testing.assert_allclose(*energies, rtol=0, atol=1e-10)
print("PASS. Absolute energy difference (Eh)", abs(energies[0] - energies[1]))
