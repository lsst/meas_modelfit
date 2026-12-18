.. _lsst.meas.modelfit-cmodel:

#################
CModel magnitudes
#################

The CModel approach to model-fit galaxy photometry (also known as the "Sloan Swindle") is an approximation to bulge+disk or Sérsic model fitting that follows this sequence:

- Fit a PSF-convolved elliptical exponential (Sérsic n=1) model to the data.
- Fit a PSF-convolved elliptical de Vaucouleurs (Sérsic n=4) model to the data.
- Holding the positions and ellipses of both models fixed (only allowing the amplitudes to vary), fit a linear combination of the two models.

In the limit of pure bulge or pure disk galaxies, this approach yields the same results as a more principled bulge+disk or Sérsic fit.
For galaxies that are a combination of the two components (or have more complicated morphologies, as of course all real galaxies do), it provides a smooth transition between the two models, and the fraction of flux in each of the two parameters is correlated with the Sérsic index and the true bulge-disk ratio.
Most importantly, this approach yielded good galaxy colors in the SDSS data processing.

In this implementation of the CModel algorithm, there are actually 4 stages:

- In the "initial" stage, a very approximate PSF-convolved elliptical model is fit, just to provide a good starting point for the subsequent exponential and de Vaucouleurs fits.
  Because shapelet and Gaussian approximations are used to convolve models with the PSF, model evaluation is much faster when only a few Gaussians are used in the approximation, as is done here.
  In the future, a simpler PSF approximation may also be used in the initial fit, but this isn't yet implemented.
  How best to make use of the initial fit (how does the initial best-fit radius typically relate to the best-fit exponential radius?), or what convergence criteria should be used in the initial fit, hasn't been researched yet.
  Following the initial fit, the question of which pixels should be included in the fit is revisited (see :cpp:struct:`~lsst::meas::modelfit::PixelFitRegionControl`).
- In the "exp" stage, an elliptical exponential profile is fit, starting from the "initial" fit results.
- In the "dev" stage, an elliptical de Vaucouleurs profile is fit, starting from the "initial" fit results.
- Holding the "exp" and "dev" ellipses fixed, a linear combination of those two profiles is fit.

In all of these steps, the centroid is held fixed at a given input value (taken from the slot centroid when the algorithm is run by the measurement framework).

.. _lsst.meas.modelfit-cmodel-units:

Units
=====

Unlike most measurement algorithms, CModel requires the exposure it's given to have both a WCS and a photometric calibration.
This is because it makes use of Bayesian priors, and hence it has to know the relationship between the raw units of the image (pixels and counts) and the global units in which the priors are defined.

In fact, all of the nonlinear fits in CModel are done in a special, local coordinate system, defined by a WCS in which the "pixels" have units of arcseconds (because an image is never created in this system, the size of the pixels doesn't matter), and in which the fluxes should be of order unity.
In addition to allowing the use of priors, this also ensures that the parameters all have the same order of magnitude, which improves the behavior of the optimizer.

See :ref:`lsst.meas.modelfit-units` for more information.

.. _lsst.meas.modelfit-cmodel-forced:

Forced photometry
=================

In forced photometry, the three nonlinear fits are replaced with amplitude-only fits, and then the final linear fit is repeated, using the ellipses from the reference catalog in all cases.
The relative amplitudes of the two components are allowed to vary in forced mode, though in the future an option to hold them fixed, as well as the ellipses, may be added.

.. _lsst.meas.modelfit-cmodel-psf:

Shapelet approximations to the PSF
==================================

The CModel algorithm relies on a multi-shapelet approximation to the PSF to convolve galaxy models.
It doesn't compute this approximation directly: for the :cpp:class:`~lsst::meas::modelfit::CModelAlgorithm` methods that take inputs directly as arguments, the PSF must be supplied as a :cpp:class:`lsst::shapelet::MultiShapeletFunction` instance.
When using source records for input and output, CModel assumes that the ``ShapeletPsfApprox`` plugin has already been run (see the ``lsst.meas.modelfit.psf`` module), and uses the fields created by that plugin to retrieve the PSF approximation.

.. _lsst.meas.modelfit-cmodel-code:

Code organization
=================

The CModel implementation consists of many classes, defined in :file:`CModel.h` and :file:`CModel.cc`.
These mostly fall into four categories:

Control structs
   C++ analogs of Python config classes: these structs contain the configuration parameters that control the behavior of the algorithm.
   These are nested: the :cpp:struct:`~lsst::meas::modelfit::CModelControl` struct contains a :cpp:struct:`~lsst::meas::modelfit::PixelFitRegionControl` instance and three :cpp:struct:`~lsst::meas::modelfit::CModelStageControl` instances (one for each of "initial", "exp", and "dev").
   The configuration of the final amplitude-only fit goes in :cpp:struct:`~lsst::meas::modelfit::CModelControl` itself; because it's a simpler linear fit, it doesn't have much in common with the first three stages.

Result structs
   While the algorithm has methods that use source records for input and output, it can also take inputs directly as arguments and return the outputs with these structs.
   Like the control structs, the main :cpp:struct:`~lsst::meas::modelfit::CModelResult` struct holds three :cpp:struct:`~lsst::meas::modelfit::CModelStageResult` structs, one for each of the three nonlinear fits.

Keys structs
   These private classes (defined in an anonymous namespace in :file:`CModel.cc`) hold the :cpp:class:`~lsst::afw::table::Key` and ``FunctorKey`` objects that provide a mapping from the result structs to schema fields.
   They also provide methods to transfer values from results to records, or the reverse.
   These are also split into a main ``CModelKeys`` struct, which holds three ``CModelStageKeys`` structs.

Impl classes
   These private classes contain the actual algorithmic code.
   Once again, there's a main implementation class (``CModelAlgorithm::Impl``) and a class for the nonlinear fitting stages (``CModelStageImpl``).

In addition to these categories, there's the :cpp:class:`~lsst::meas::modelfit::CModelAlgorithm` class, which is the public C++ interface to all of this, and the ``CModelStageData`` class, a private class that aggregates per-source state and makes it easier to pass it around.
