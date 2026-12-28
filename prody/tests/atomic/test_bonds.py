"""This module contains unit tests for bonds and bond orders."""

import numpy as np
from numpy.testing import assert_array_equal

from prody.tests import TestCase

from prody import AtomGroup


def ag(n=5):
    ag = AtomGroup('test')
    ag.setCoords(np.zeros((n, 3), float))
    ag.setNames(['A%d' % i for i in range(n)])
    return ag


class TestBondOrders(TestCase):

    def testOrdersFollowTheirBonds(self):
        """An order must describe the bond it was given for.

        setBonds sorts the rows and de-duplicates them, so a bond list that is
        not already in lexicographic order comes out permuted.  The orders have
        to be permuted with it."""

        a = ag()
        a.setBonds([[0, 1], [1, 3], [1, 2]], [1, 3, 2])
        for i, j, order in [(0, 1, 1), (1, 3, 3), (1, 2, 2)]:
            self.assertEqual(
                a._bondOrders[a._bondIndex['%d %d' % (i, j)]], order,
                'bond (%d, %d) does not have the order it was given' % (i, j))

    def testSortedInputIsUnchanged(self):
        """The case that already worked must keep working."""

        a = ag()
        a.setBonds([[0, 1], [1, 2], [1, 3]], [1, 2, 3])
        assert_array_equal(a._bondOrders, [1, 2, 3])

    def testReversedPairsAreTheSameBond(self):
        """(j, i) is (i, j), and carries the same order."""

        a = ag()
        a.setBonds([[1, 0], [3, 1], [2, 1]], [1, 3, 2])
        for i, j, order in [(0, 1, 1), (1, 3, 3), (1, 2, 2)]:
            self.assertEqual(
                a._bondOrders[a._bondIndex['%d %d' % (i, j)]], order)

    def testDuplicateBondDoesNotRaise(self):
        """np.unique drops the repeat, so the stored arrays stay the same
        length as each other -- which the length check in setBondOrders used
        to reject."""

        a = ag()
        a.setBonds([[0, 1], [1, 0], [1, 2]], [2, 2, 1])
        self.assertEqual(a.numBonds(), 2)
        self.assertEqual(len(a._bondOrders), 2)
        self.assertEqual(a._bondOrders[a._bondIndex['0 1']], 2)
        self.assertEqual(a._bondOrders[a._bondIndex['1 2']], 1)

    def testLengthMismatchStillRaises(self):

        a = ag()
        self.assertRaises(ValueError, a.setBonds, [[0, 1], [1, 2]], [1])

    def testNoOrders(self):

        a = ag()
        a.setBonds([[0, 1], [1, 2]])
        self.assertIsNone(a._bondOrders)
