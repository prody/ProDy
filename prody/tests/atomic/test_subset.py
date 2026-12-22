import numpy
from numpy.testing import *

from prody import AtomGroup
from prody.tests.datafiles import *

from prody.tests import unittest, TEMPDIR

ATOMS = parseDatafile('1ubi')
ATOMS.setData('ones', numpy.zeros(len(ATOMS)))

class TestUserData(unittest.TestCase):

    def testSetData(self):

        ATOMS[:10].setData('ones', 1)
        ATOMS[10:].setData('ones', 1)
        assert_equal(ATOMS.getData('ones'), numpy.ones(len(ATOMS)))


class TestResidueSelstr(unittest.TestCase):

    def testInsertionCodeWithoutChain(self):

        atoms = AtomGroup('test')
        atoms.setCoords(numpy.zeros((4, 3)))
        atoms.setNames(['N', 'CA', 'N', 'CA'])
        atoms.setResnums([1, 1, 1, 1])
        atoms.setIcodes(['A', 'A', 'B', 'B'])
        residues = list(atoms.select('name CA').getHierView().iterResidues())
        self.assertEqual(len(residues), 2)
        for residue, index in zip(residues, [1, 3]):
            selected = atoms.select(residue.getSelstr())
            self.assertEqual(selected.getIndices().tolist(), [index])
