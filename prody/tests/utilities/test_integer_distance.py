import numpy as np

from prody.utilities.misctools import getDistance


def test_integer_distance():
    origin = np.zeros(3, dtype=np.uint16)
    point = np.array([300, 400, 0], dtype=np.uint16)
    assert getDistance(origin, point) == 500
    assert getDistance(point, origin) == 500
    cell = np.array([302., 403., 100.])
    np.testing.assert_allclose(getDistance(point, origin, cell), np.sqrt(13))
