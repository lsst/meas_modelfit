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
import numpy
import logging

import lsst.utils.tests
import lsst.utils.logging
import lsst.meas.modelfit

#   Set trace to 0-5 to view debug messages.  Level 5 enables all traces.
lsst.utils.logging.trace_set_at("lsst.meas.modelfit.optimizer", 5)
log = logging.getLogger("lsst.meas.modelfit.optimizer")


class OptimizerTestCase(lsst.utils.tests.TestCase):

    def setUp(self):
        numpy.random.seed(500)

    def testTrustRegionSolver(self):
        tolerance = 1E-6
        # start with some positive definite matrices, constructed from random least-squares problems
        log.info("Testing solveTrustRegion with positive-definite matrices")
        m = numpy.random.randn(30, 5)
        y = numpy.random.randn(30)
        f = numpy.dot(m.transpose(), m)
        g = numpy.dot(m.transpose(), y)
        x = numpy.zeros(5)
        for r in numpy.linspace(1E-3, 0.8, 5):
            lsst.meas.modelfit.solveTrustRegion(x, f, g, r, tolerance)
            self.assertLessEqual(numpy.linalg.norm(x), r * (1.0 + tolerance))
        # now we try some matrices with zero eigenvalues due to model degeneracies
        log.info("Testing solveTrustRegion with positive-semidefinite matrices")
        m[:, -1] = m[:, 0]
        f = numpy.dot(m.transpose(), m)
        g = numpy.dot(m.transpose(), y)
        for r in numpy.linspace(1E-3, 0.8, 5):
            lsst.meas.modelfit.solveTrustRegion(x, f, g, r, tolerance)
            self.assertLessEqual(numpy.linalg.norm(x), r * (1.0 + tolerance))
        m[:, -2] = m[:, 1]
        f = numpy.dot(m.transpose(), m)
        g = numpy.dot(m.transpose(), y)
        for r in numpy.linspace(1E-3, 0.8, 5):
            lsst.meas.modelfit.solveTrustRegion(x, f, g, r, tolerance)
            self.assertLessEqual(numpy.linalg.norm(x), r * (1.0 + tolerance))
        log.info("Testing solveTrustRegion with indefinite matrices")
        for i in range(3):
            m = numpy.random.randn(5, 5)
            f = m + m.transpose()
            g = numpy.random.randn(5)
            for r in numpy.linspace(1E-3, 0.8, 5):
                lsst.meas.modelfit.solveTrustRegion(x, f, g, r, tolerance)
                self.assertLessEqual(numpy.linalg.norm(x), r * (1.0 + tolerance))

    @staticmethod
    def findMinimum(f, g, r):
        """Find the minimum of g*x + x*f*x/2 for |x| <= r by bisection.

        The minimum in the sphere is at -(f + mu)^-1 g with a positive
        semidefinite matrix f + mu, and mu is zero unless |x| = r.
        """
        values, vectors = numpy.linalg.eigh(f)
        q = numpy.dot(vectors.transpose(), g)
        if values[0] > 0.0 and numpy.linalg.norm(q/values) <= r:
            return -numpy.dot(vectors, q/values)
        low = max(0.0, -values[0])
        high = low + numpy.linalg.norm(g)/r
        for _ in range(200):
            mu = 0.5*(low + high)
            if numpy.linalg.norm(q/(values + mu)) > r:
                low = mu
            else:
                high = mu
        return -numpy.dot(vectors, q/(values + high))

    def testTrustRegionMinimum(self):
        """Test that solveTrustRegion finds the minimum in the sphere for any
        number of negative eigenvalues.
        """
        x = numpy.zeros(4)
        for nNegative in range(5):
            for i in range(200):
                rotation = numpy.linalg.qr(numpy.random.randn(4, 4))[0]
                values = numpy.exp(numpy.random.uniform(-2, 2, 4))
                values[:nNegative] *= -1
                f = numpy.linalg.multi_dot([rotation, numpy.diag(values), rotation.transpose()])
                g = numpy.random.randn(4)
                r = numpy.exp(numpy.random.uniform(-3, 1))
                lsst.meas.modelfit.solveTrustRegion(x, f, g, r, 1E-8)
                best = self.findMinimum(f, g, r)
                self.assertLessEqual(numpy.linalg.norm(x), r*(1 + 1E-6))
                found, expected = (numpy.dot(s, g) + 0.5*numpy.dot(s, numpy.dot(f, s)) for s in (x, best))
                self.assertFloatsAlmostEqual(found, expected, rtol=1E-6,
                                             msg=f"{nNegative} negative eigenvalues, problem {i}")

    def testTrustRegionHardCase(self):
        """Test solveTrustRegion with a gradient that has no component along
        the eigenvector of the negative eigenvalue.
        """
        values = numpy.array([-1.0, 2.0, 3.0, 4.0])
        g = numpy.array([0.0, 0.3, -0.4, 0.5])
        r = 1.0
        x = numpy.zeros(4)
        lsst.meas.modelfit.solveTrustRegion(x, numpy.diag(values), g, r, 1E-8)
        self.assertFloatsAlmostEqual(x[1:], -g[1:]/(values[1:] + 1.0), rtol=1E-6)
        self.assertFloatsAlmostEqual(numpy.linalg.norm(x), r, rtol=1E-6)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
