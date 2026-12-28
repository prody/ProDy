"""This module contains unit tests for :mod:`~prody.atomic`."""

import os.path
import pickle

from numpy.testing import *

from prody import *
from prody import LOGGER
from prody.atomic.fields import READONLY
from prody.tests import unittest, TEMPDIR
from prody.tests.datafiles import *

LOGGER.verbosity = 'none'

ATOL = 1e-5
RTOL = 0

ATOMS = parseDatafile('multi_model_truncated', subset='ca')


class TestCopying(unittest.TestCase):

    def TestCopyAtomGroup(self):

        atoms = ATOMS.copy()

        assert_equal(atoms.getCoordsets(), ATOMS.getCoordsets())
        for label in ATOMS.getDataLabels():
            if label in READONLY:
                continue
            assert_equal(atoms.getData(label), ATOMS.getData(label))

    def TestCopyChain(self):

        CHAIN = ATOMS['A']
        chain = CHAIN.copy()

        assert_equal(chain.getCoordsets(), CHAIN.getCoordsets())
        for label in ATOMS.getDataLabels():
            if label in READONLY:
                continue
            assert_equal(chain.getData(label), CHAIN.getData(label),
                         'failed to copy ' + label)

    def TestCopyAtom(self):

        ATOM = ATOMS[0]
        atom = ATOM.copy()

        assert_equal(atom[0].getCoordsets(), ATOM.getCoordsets())
        for label in ATOMS.getDataLabels():
            if label in READONLY:
                continue
            assert_equal(atom[0].getData(label), ATOM.getData(label),
                         'failed to copy ' + label)


    def TestCopySelstr(self):

        SELECTION = ATOMS.calpha
        selection = SELECTION.copy()

        assert_equal(selection.getCoordsets(), SELECTION.getCoordsets())
        for label in ATOMS.getDataLabels():
            if label in READONLY:
                continue
            assert_equal(selection.getData(label), SELECTION.getData(label),
                         'failed to copy ' + label)

class TestSaveLoad(unittest.TestCase):

    def testSaveLoad(self):

        filename = saveAtoms(ATOMS, os.path.join(TEMPDIR, 'atoms'))
        assert_equal(filename, os.path.join(TEMPDIR, 'atoms.ag.npz'))

        atoms = loadAtoms(filename)
        assert_equal(atoms.getCoordsets(), ATOMS.getCoordsets())
        for label in ATOMS.getDataLabels():
            assert_equal(atoms.getData(label), ATOMS.getData(label),
                         'failed to load ' + label)


class TestPickling(unittest.TestCase):

    def testAtomGroup(self):

        atoms1 = parseDatafile('multi_model_truncated', subset='ca')
        atoms2 = pickle.loads(pickle.dumps(atoms1))
        s1 = atoms1.__getstate__()
        s2 = atoms2.__getstate__()
        for key in s1:
            if key == '_hv':
                continue # new objects are created by __getstate__
            assert_equal(s1[key], s2[key])
        self.assertEqual(atoms1, atoms2)

    def testSelection(self):

        sel = parseDatafile('multi_model_truncated', subset='ca')[:3]
        self.assertEqual(sel, pickle.loads(pickle.dumps(sel)))

    def testAtom(self):

        atom = parseDatafile('multi_model_truncated', subset='ca')[0]
        self.assertEqual(atom, pickle.loads(pickle.dumps(atom)))


class TestAtomIterations(unittest.TestCase):

    def testAtomGroup(self):

        self.assertEqual(len(list(ATOMS.iterAtoms())), ATOMS.numAtoms())


    def testChain(self):

        sel = ATOMS['A']
        self.assertEqual(len(list(sel.iterAtoms())), sel.numAtoms())

    def testResidue(self):

        sel = ATOMS['A', 10]
        self.assertEqual(len(list(sel.iterAtoms())), sel.numAtoms())

    def testSelection(self):

        sel = ATOMS.ca
        self.assertEqual(len(list(sel.iterAtoms())), sel.numAtoms())

    def testAtomMap(self):

        sel = AtomMap(ATOMS, range(10), mapping=range(10), dummies=[10,11])
        self.assertEqual(len(list(sel.iterAtoms())), sel.numAtoms())


class TestInferBonds(unittest.TestCase):

    def setUp(self):

        self.atoms = parseDatafile('1ubi')

    def testBruteForce(self):
        """Compare inferred bonds with a search over all pairs of atoms."""

        coords = self.atoms.getCoords()
        distances = buildDistMatrix(coords)
        for max_bond, min_bond in [(1.6, 0), (2.0, 1.4)]:
            expected = [(i, j) for i, j in zip(*distances.nonzero())
                        if i < j and min_bond < distances[i, j] <= max_bond]
            bonds = self.atoms.inferBonds(max_bond, min_bond)
            self.assertEqual([tuple(bond.getIndices()) for bond in bonds],
                             expected)
            assert_equal(self.atoms._bonds, expected)

    def testSetBonds(self):

        self.assertGreater(len(self.atoms.inferBonds(set_bonds=False)), 0)
        self.assertIsNone(self.atoms.getBonds())

    def testNoBonds(self):

        self.assertEqual(len(self.atoms.inferBonds(max_bond=0.1)), 0)
        self.assertIsNone(self.atoms.getBonds())

    def testNoCoordinates(self):

        atoms = AtomGroup()
        atoms.setNames(['N', 'CA'])
        self.assertRaises(AttributeError, atoms.inferBonds)
