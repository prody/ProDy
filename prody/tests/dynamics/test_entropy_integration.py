from unittest.mock import Mock, patch

import numpy as np

from prody.dynamics import entropy


def test_entropy_integration():
    model = Mock(spec=entropy.NMA)
    model.is3d.return_value = False
    model.numAtoms.return_value = 2
    samples = np.array([[1., 2.], [3., 4.]])
    with patch.object(entropy, 'calcAllEntropyTransfer', return_value=samples):
        result = entropy.calcOverallNetEntropyTransfer(model)
    np.testing.assert_allclose(result, (5 - 1e-6) * np.array([[0., 2.], [3., 0.]]))
