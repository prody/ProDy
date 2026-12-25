import numpy as np

from prody.measure.measure import getDihedral


def test_batch_dihedral_matches_individual_angles():
    a = np.array([[0., 1., 0.]] * 2)
    b = np.zeros((2, 3))
    c = np.array([[1., 0., 0.]] * 2)
    d = np.array([[1., -1., 0.], [1., 0., 1.]])
    expected = [getDihedral(*points) for points in zip(a, b, c, d)]
    assert expected[0] == 180
    np.testing.assert_allclose(getDihedral(a, b, c, d), expected)
