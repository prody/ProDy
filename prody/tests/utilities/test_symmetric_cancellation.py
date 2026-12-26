import numpy as np

from prody.utilities.misctools import makeSymmetric


def test_symmetric_cancellation():
    upper = np.array([[0., 1., -1.], [0., 0., 0.], [0., 0., 0.]])
    expected = upper + upper.T
    np.testing.assert_array_equal(makeSymmetric(upper.copy()), expected)
    np.testing.assert_array_equal(makeSymmetric(upper.T.copy()), expected)
