import numpy as np

from prody.measure.measure import getAngle


def test_collinear_angle():
    v = np.array([[-0.9217254, -0.45772582, 0.22019513]], dtype=np.float32)
    origin = np.zeros_like(v)
    np.testing.assert_allclose(getAngle(v, origin, 3 * v), [0.0], atol=0.05)
    np.testing.assert_allclose(getAngle(v, origin, -3 * v), [180.0], atol=0.05)
