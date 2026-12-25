import unittest

import numpy as np

from prody.measure import calcMSF, calcRMSF


class Frames:
    def __init__(self, xyz):
        self.xyz = xyz
        self.index = 1

    def numFrames(self):
        return len(self.xyz)

    def numSelected(self):
        return self.xyz.shape[1]

    def nextIndex(self):
        return self.index

    def goto(self, index):
        self.index = index

    def reset(self):
        self.goto(0)

    def __iter__(self):
        for coords in self.xyz:
            self.coords = coords
            self.index += 1
            yield self

    def superpose(self):
        pass

    def _getCoords(self):
        return self.coords


class TestMSFPrecision(unittest.TestCase):
    def test_float32_fluctuations(self):
        xyz = np.full((1000, 2, 3), 100.1, dtype=np.float32)
        xyz[::2, 0, 0] += 0.02
        expected = xyz.astype(float).var(axis=0).sum(axis=1)
        frames = Frames(xyz)
        for source in (frames, xyz):
            np.testing.assert_allclose(calcMSF(source), expected, atol=1e-12)
            np.testing.assert_allclose(calcRMSF(source), np.sqrt(expected), atol=1e-10)
        self.assertEqual(frames.nextIndex(), 1)
