from os import listdir
from shutil import rmtree
from tempfile import mkdtemp
from os.path import join

from numpy import loadtxt
from numpy.testing import assert_allclose

from prody import calcMSAOccupancy, parseMSA
from prody.apps.evol_apps.evol_occupancy import evol_occupancy
from prody.tests import TestCase
from prody.tests.datafiles import pathDatafile


class TestEvolOccupancy(TestCase):

    def setUp(self):

        self.msa = pathDatafile('msa_Cys_knot.fasta')
        self.outdir = mkdtemp()

    def tearDown(self):

        rmtree(self.outdir)

    def testOutputFilenames(self):

        for occaxis, axes in [('row', ['row']), ('col', ['col']),
                              ('both', ['col', 'row'])]:
            prefix = 'occ_' + occaxis
            evol_occupancy(self.msa, occaxis=occaxis,
                           prefix=join(self.outdir, prefix))
            files = sorted(f for f in listdir(self.outdir)
                           if f.startswith(prefix))
            self.assertEqual(files,
                             [prefix + '_' + axis + '.txt' for axis in axes])
            for axis, filename in zip(axes, files):
                assert_allclose(loadtxt(join(self.outdir, filename)),
                                calcMSAOccupancy(parseMSA(self.msa), axis),
                                rtol=1e-5)
