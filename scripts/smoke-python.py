"""Check a wheel or sdist installed in an isolated environment."""

import sys

import numpy as np
import randompack
import varmapack as vp

if vp.__version__ != sys.argv[1]:
    sys.exit(f"Unexpected version {vp.__version__} at {vp.__file__}")

np.testing.assert_allclose(vp.cov2corr(np.eye(2)), np.eye(2))
t = vp.gamma_times(5, np.inf, 0.5)
np.testing.assert_allclose(t, np.arange(5) / 2)
ou = vp.OUModel([1], [[1]])
slepian = vp.SlepianModel([[0.5]], [[1.25]])
rng = randompack.Rng()
for model in (ou, slepian):
    x = model.sim(t, nrep=2, rng=rng)
    np.testing.assert_equal(x.shape, (2, 5, 1))
    np.testing.assert_equal(np.isfinite(x).all(), True)
np.testing.assert_allclose(ou.specrad(0.5), np.exp(-0.5))
np.testing.assert_allclose(ou.acvf(0.5), [[np.exp(-0.5)]])
np.testing.assert_allclose(slepian.acvf(0.5), [[0.875]])
print("Smoke test passed:", vp.__version__, vp.__file__)
