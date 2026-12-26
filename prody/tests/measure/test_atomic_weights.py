from unittest.mock import Mock

import numpy as np

from prody.measure.measure import getWeights


def test_atom_weights():
    atoms = [Mock(spec=["getMasses"]) for _ in range(2)]
    atoms[0].getMasses.return_value = 12.01
    atoms[1].getMasses.return_value = 16.00
    np.testing.assert_allclose(getWeights(atoms), [12.01, 16.00])
