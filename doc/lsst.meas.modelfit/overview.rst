.. _lsst.meas.modelfit-overview:

####################################
Source measurement via model fitting
####################################

The meas_modelfit package contains code for fitting PSF-convolved models of astronomical objects to data.
This includes both traditional fitting with "greedy" derivative-based optimizers, and Monte Carlo exploration with adaptive importance sampling.

The galaxy modeling code can be roughly divided into two levels:

- C++ code in meas_modelfit that represents the various aspects of the fitting problems: models, fitters, likelihoods, priors, and so on.

- Low-level C++ code (in the shapelet package, not meas_modelfit) that convolves and evaluates the galaxy models.
  It's assumed that all galaxy models can be represented in terms of one or more shapelet expansions.
  In most cases, we use fixed-index Sérsic profiles (or linear combinations of such profiles), approximated with sums of Gaussians.
  These are then convolved with PSF models that are expanded as sums of shapelets.

The code in meas_modelfit is discussed in the next few sections, with links to the API documentation of individual classes.
For more information on the low-level model evaluation code, see the :ref:`lsst::shapelet <cpp-api-lsst-shapelet>` namespace, and in particular the :cpp:class:`lsst::shapelet::MultiShapeletBasis` and :cpp:class:`lsst::shapelet::MultiShapeletMatrixBuilder` classes.

The :ref:`CModel <lsst.meas.modelfit-cmodel>` algorithm, which is the main user of this code, is described on its own page.

.. _lsst.meas.modelfit-parameters:

Models and parameters
=====================

The :cpp:class:`~lsst::meas::modelfit::Model` class defines a number of different types of parameters, and understanding the relationships between these parameters is crucial to understanding how the package works.

The :cpp:class:`~lsst::meas::modelfit::Model` class represents a particular parametrized form and defines how it's mapped to shapelet expansions for convolution and evaluation.
An instance of :cpp:class:`~lsst::meas::modelfit::Model` doesn't itself contain parameters: we have one :cpp:class:`~lsst::meas::modelfit::Model` instance for a particular fitting configuration, not one instance per fitted object.
:cpp:class:`~lsst::meas::modelfit::Model` splits its parameters into three separate arrays:

``nonlinear``
   The nonlinear parameters of the model that are fit for.
   These usually define one or more ellipses.
   In the mathematical notation used throughout the meas_modelfit documentation, the symbol :math:`\theta` is used for the nonlinear parameters.

``amplitudes``
   The linear parameters of the model, in the sense that an evaluation of the model on a pixel grid can be represented by a matrix that is multiplied by the amplitude vector (see :cpp:class:`~lsst::meas::modelfit::Likelihood`).
   The symbol :math:`\alpha` is used to represent the amplitudes in mathematical notation.

``fixed``
   Nonlinear parameters that aren't fit for, but are rather held fixed at their initial values.
   It's particularly common to fix the position parameters of the model.
   The fixed parameters can't just be subsumed into the definition of the :cpp:class:`~lsst::meas::modelfit::Model` instance itself, as the fixed parameters may change from source to source, but the :cpp:class:`~lsst::meas::modelfit::Model` instance is defined purely by the configuration.

Because the model is linear in the amplitudes, and we assume Gaussian noise on the data, we know that the likelihood is Gaussian in the amplitude parameters.
Fitters can use this in different ways to reduce the dimensionality of the fit:

- In "direct" fitting, the parameter vector explored by the fitter is simply the concatenation of the ``nonlinear`` vector with the ``amplitudes`` vector: the full space is explored at once, and the special nature of the amplitudes isn't taken advantage of.

- In "marginal" or "nested" fitting, the parameter vector explored by the fitter is just the ``nonlinear`` vector.
  At each point in the nonlinear parameter space, the amplitude dimensions are analytically marginalized over or otherwise projected out, and the information necessary to reconstruct them is stored with each sample.

.. _lsst.meas.modelfit-likelihood:

Likelihood, objective, and prior
================================

The :cpp:class:`~lsst::meas::modelfit::Likelihood` class represents the comparison between data and the evaluation of a :cpp:class:`~lsst::meas::modelfit::Model` in the coordinate and photometric system of that data.
The data can correspond to a single image, or to multiple images that are fit simultaneously.
:cpp:class:`~lsst::meas::modelfit::Likelihood` also handles the inverse-variance weighting of both the model and the data, so the two can be compared directly.
It doesn't actually compute the likelihood or log-likelihood values, however: it simply stores the weighted data, and computes a pixelized model that can be compared with it.

It's the responsibility of the objective classes to take the :cpp:class:`~lsst::meas::modelfit::Likelihood` and actually compare the data and the model in a way that is useful for a particular fitter.
There are different objective classes, with different APIs, for sampling (:cpp:class:`~lsst::meas::modelfit::SamplingObjective`) and optimization (:cpp:class:`~lsst::meas::modelfit::OptimizerObjective`), reflecting the fact that slightly different quantities need to be computed in these cases.

In addition to the :cpp:class:`~lsst::meas::modelfit::Likelihood`, the objective classes also include a Bayesian prior, represented by the :cpp:class:`~lsst::meas::modelfit::Prior` class.
For example, :cpp:class:`~lsst::meas::modelfit::MixturePrior` uses the :cpp:class:`~lsst::meas::modelfit::Mixture` class to represent the prior on the nonlinear parameters, along with a flat prior for the amplitudes (though the amplitudes are required to be nonnegative).
Using a flat prior for the amplitudes means that the posterior probability, as well as the likelihood, is Gaussian in the amplitudes, but the nonnegative constraint means that it's truncated.
As a result, priors offload many of their more complex numerical calculations to the :cpp:class:`~lsst::meas::modelfit::TruncatedGaussian` class (see :ref:`lsst.meas.modelfit-truncated-gaussian-math`).
The other concrete priors are :cpp:class:`~lsst::meas::modelfit::SoftenedLinearPrior` and :cpp:class:`~lsst::meas::modelfit::SemiEmpiricalPrior`.

.. _lsst.meas.modelfit-units:

Units and coordinate systems
============================

All parameters in meas_modelfit are defined in coordinate and photometric systems that are unique to each object (or perhaps to a small group of neighboring objects).

The coordinate system is a local TAN projection centered on the object, with arcsecond-size pixels.
This allows the model to be defined in a coordinate system that can be trivially converted to celestial coordinates with no changes in ellipticity, while keeping radius parameters around unity.
It also allows the prior probability of a set of parameters to be evaluated directly, without transforming the prior to different coordinate systems.

We also define a custom photometric system for each source, using a crudely-estimated nominal magnitude (provided as an input to the fitting code; usually this is a simple aperture magnitude).
The photometric system is set such that this nominal magnitude corresponds to unit flux, ensuring that the amplitude parameters also remain of order unity.
This helps avoid numerical problems, and (along with the choice of arcseconds for radius units and a sensible definition of ellipticity) avoids rescaling parameters within the fitters when using algorithms that must define sensible norms over the parameter space.

See the :cpp:class:`~lsst::meas::modelfit::UnitSystem` and :cpp:class:`~lsst::meas::modelfit::UnitTransformedLikelihood` classes for more information on the unit systems and transforms.

.. _lsst.meas.modelfit-fitters:

Samplers and optimizers
=======================

There are two very different kinds of fitters:

- Monte Carlo sampling with "adaptive importance sampling" (:cpp:class:`~lsst::meas::modelfit::AdaptiveImportanceSampler`).
  With this approach, a Monte Carlo exploration of the full posterior probability is performed, using an analytic "proposal" distribution as a guess that helps to draw weighted samples from the true posterior.
  A mixture of Student's T or Gaussian distributions is used as the proposal (see the :cpp:class:`~lsst::meas::modelfit::Mixture` class), and it's iteratively improved based on the weights of the samples that are drawn.
  For a more complete discussion of adaptive importance sampling with mixtures, see `Wraith et al. 2009 <https://ui.adsabs.harvard.edu/abs/2009PhRvD..80b3507W>`_.

- Greedy, derivative-based optimization using a trust-region-based Gauss-Newton algorithm (:cpp:class:`~lsst::meas::modelfit::Optimizer`).
  This is very similar to the popular Levenberg-Marquardt algorithm (which is effectively a trust-region method, as its damping parameter :math:`\mu` at any iteration corresponds exactly to a trust radius), but it's extended in two ways.
  First, it's adapted to include a Bayesian prior, simply by including the derivatives of the prior when a quadratic approximation to the log posterior is computed at each point.
  In addition, it performs a symmetric rank-1 secant approximation to the residual term in the second derivative, which would otherwise be ignored by a Gauss-Newton method such as Levenberg-Marquardt.
  This should allow the method to perform better in problems with large residuals.
  This plays the same role as the switch to a full quasi-Newton method, such as dogleg BFGS, in some popular "hybrid" Levenberg-Marquardt algorithms, but it does so without sacrificing the second-derivative information provided by the Gauss-Newton approach.
