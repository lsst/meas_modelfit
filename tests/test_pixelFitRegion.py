#
# LSST Data Management System
#
# Copyright 2008-2016  AURA/LSST.
#
# This product includes software developed by the
# LSST Project (http://www.lsst.org/).
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the LSST License Statement and
# the GNU General Public License along with this program.  If not,
# see <https://www.lsstcorp.org/LegalNotices/>.
#
import unittest

import lsst.utils.tests
from lsst.afw.geom.ellipses import Quadrupole
from lsst.meas.modelfit import PixelFitRegion, PixelFitRegionControl


class PixelFitRegionTestCase(lsst.utils.tests.TestCase):

    def setUp(self):
        self.ctrl = PixelFitRegionControl()
        self.psf = Quadrupole(3.0, 3.0, 0.0)
        self.deconvolved = Quadrupole(7.0, 5.0, 1.0)

    def makeEllipse(self, alpha):
        """Return the deconvolved ellipse with its radius multiplied by alpha,
        convolved with the scaled PSF.
        """
        ellipse = Quadrupole(self.deconvolved)
        ellipse.scale(alpha)
        psf = Quadrupole(self.psf)
        psf.scale(self.ctrl.nPsfSigmaGrow)
        return ellipse.convolve(psf)

    def testApplyEllipse(self):
        """Test that the area is kept if the factor for the radius is between
        the limits.
        """
        for fraction in (0.1, 0.5, 0.9):
            alpha = self.ctrl.nFitRadiiMin + fraction*(self.ctrl.nFitRadiiMax - self.ctrl.nFitRadiiMin)
            expected = self.makeEllipse(alpha)
            radius2 = expected.getDeterminantRadius()**2
            region = PixelFitRegion(self.ctrl, Quadrupole(radius2, radius2, 0.0))
            self.assertFalse(region.applyEllipse(self.deconvolved, self.psf))
            self.assertFalse(region.usedMinEllipse)
            self.assertFalse(region.usedMaxEllipse)
            self.assertFloatsAlmostEqual(region.ellipse.getParameterVector(), expected.getParameterVector(),
                                         rtol=1E-12)

    def testLimits(self):
        """Test that the factor for the radius is limited."""
        for radius2, alpha in ((1.0, self.ctrl.nFitRadiiMin), (1000.0, self.ctrl.nFitRadiiMax)):
            region = PixelFitRegion(self.ctrl, Quadrupole(radius2, radius2, 0.0))
            self.assertTrue(region.applyEllipse(self.deconvolved, self.psf))
            self.assertEqual(region.usedMinEllipse, alpha == self.ctrl.nFitRadiiMin)
            self.assertEqual(region.usedMaxEllipse, alpha == self.ctrl.nFitRadiiMax)
            self.assertFloatsAlmostEqual(region.ellipse.getParameterVector(),
                                         self.makeEllipse(alpha).getParameterVector(), rtol=1E-12)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
