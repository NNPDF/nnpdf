.. _vptheorycov-nuclear:

Nuclear and deuteron uncertainties
==================================

Data taken on nuclear targets are described with free-proton PDFs only up to
nuclear effects. Following :cite:p:`Ball:2018twp,Ball:2020xqw` and the NNPDF4.0
determination :cite:p:`nnpdf40`, these effects are accounted for as a theory
covariance matrix, which is added to the experimental one in the fit.

The matrix is built by the stand-alone script
`nuclear_covmat.py <https://github.com/NNPDF/nnpdf/tree/master/validphys2/src/validphys/theorycovariance/nuclear_covmat.py>`_
in the ``theorycovariance`` module. Its output is a ``.csv`` file that is passed
to the fit as a user covariance matrix (see :ref:`below <nuclear-in-fit>`).


Definition
----------

For each data point :math:`i` on a nuclear target :math:`N`, and for each
replica :math:`n = 1, \dots, N_{\rm rep}` of the PDF set chosen for that
target, the shift with respect to the free-proton prediction is

.. math::

   \Delta_i^{(n)} = T_i^N\left[f_N^{(n)}\right] - T_i^N\left[f_p\right],

where :math:`f_p` is the central member of a reference proton PDF. The theory
covariance matrix is then

.. math::

   S_{ij} = \frac{1}{N_{\rm rep}} \sum_{n=1}^{N_{\rm rep}} \Delta_i^{(n)} \Delta_j^{(n)}
   = \left(\beta\beta^T\right)_{ij}, \qquad \beta_i^{(n)} = \frac{\Delta_i^{(n)}}{\sqrt{N_{\rm rep}}}.

This corresponds to Eqs. (5)-(6) of :cite:p:`Ball:2018twp`: since
:math:`\Delta` is computed with respect to the proton prediction rather than to
the average nuclear prediction, :math:`S` accounts both for the nuclear
correction and for its uncertainty.


Nuclear PDFs
------------

Following the NNPDF4.0 procedure:

* **Heavy nuclei** (CHORUS on Pb, NuTeV on Fe, E605 on Cu) use the replicas of
  nNNPDF3.0 :cite:p:`AbdulKhalek:2022fyi`. The reference proton
  (``--proton-pdf``) is by default the free proton of nNNPDF3.0,
  ``nNNPDF30_nlo_as_0118_p``, for consistency with the nuclear sets.
* **Deuteron** (SLAC, BCDMS, NMC :math:`d/p`, E866, E906) uses a self-determined
  deuteron PDF, i.e. a fit to deuteron data only (``--deuteron-pdf``),
  by default the NNPDF4.0 deuteron fit ``210525-ern-002``. The reference proton
  (``--deuteron-reference``) is by default ``210219-01-rs-nnpdf40-baseline``,
  the proton fit used with it in NNPDF4.0.

.. warning::
   The FK tables of nuclear targets take a PDF in the *proton* convention and
   build the nucleus internally by isospin. The nNNPDF3.0 sets must therefore be
   the bound-proton sets (``nNNPDF30_nlo_as_0118_p_Pb208``, ``_p_Fe56``,
   ``_p_Cu64``), not the average-nucleon ones (e.g. ``..._A208_Z82``), which
   would apply the isospin rotation twice. The bound-proton sets are not in the
   LHAPDF index; ``--download`` fetches them from the NNPDF server. The
   deuteron PDF must be in the same convention, as is the case for a set fitted
   with the deuteron FK tables.


How the predictions are computed
--------------------------------

Predictions use the theory, cuts and C-factors of the fit runcard, so that the
matrix is defined on the same data points as the fit. The proton predictions are
cross-checked against ``validphys.convolution``.

Only the parts of an observable that involve a nucleus receive the nuclear PDF:

* **Ratios** (NMC :math:`F_2^d/F_2^p`, E866 and E906
  :math:`\sigma_{pd}/2\sigma_{pp}`): the proton denominator is computed with the
  reference proton PDF in both :math:`T^N[f_N]` and :math:`T^N[f_p]`, i.e. it is
  kept fixed.
* **Heavy-nuclear Drell-Yan** (E605 p-Cu): the beam is a free proton
  (reference PDF) and the target receives the nuclear replicas. The slot of the
  FK table holding the target is identified from its sensitivity to a
  proton-neutron rotation, and can be fixed with ``--target-slot``.
* **Deuteron Drell-Yan** (numerator of E866 and E906): the data constrain the
  product of beam and target distributions replica by replica, while the
  large-:math:`x` antiquarks of the target alone are poorly constrained.
  Pairing deuteron replicas with a different proton in the beam would therefore
  produce a spurious, very large uncertainty.


Correlations
------------

Points sharing a replica index are correlated. As in NNPDF4.0:

* all heavy-nuclear points (Pb, Fe and Cu) are correlated with each other,
  through the common nNNPDF3.0 replica index;
* all deuteron points are correlated with each other;
* heavy-nuclear and deuteron points are uncorrelated, since they come from
  independent PDF sets.


Usage
-----

The datasets in the fit must be in variants *without* the built-in
``NUCLEAR``/``DEUTERON`` systematics, which would otherwise be double counted.
The script checks this and stops if it finds them.

.. code:: bash

   vp-nuclearcovmat --runcard fit.yml \
       [--output nuclear_covmat.csv --download]

(or ``python -m validphys.theorycovariance.nuclear_covmat`` with the same
arguments), which uses the default PDF sets described above. Only the datasets
of the runcard affected by nuclear effects are
used; all other datasets are ignored. The main options are:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``--runcard``
     - fit runcard providing datasets, variants, theory ID, cuts and C-factors
   * - ``--proton-pdf``
     - reference proton PDF for heavy nuclei, central member (default ``nNNPDF30_nlo_as_0118_p``)
   * - ``--npdf-family``
     - nuclear PDF family for heavy nuclei (default ``nNNPDF30_nlo_as_0118``)
   * - ``--deuteron-pdf``
     - self-determined deuteron PDF (default ``210525-ern-002``)
   * - ``--deuteron-reference``
     - reference proton PDF for the deuteron, dentral member (default: ``210219-01-rs-nnpdf40-baseline``)
   * - ``--save-nuisances``
     - also write the nuisance vectors :math:`\beta`
   * - ``--target-slot DATASET=1|2``
     - fix the target slot of a heavy-nuclear Drell-Yan dataset
   * - ``--isospin-tol``
     - tolerance of the check that deuteron FK tables are isoscalar
   * - ``--download``
     - download missing nNNPDF3.0 sets
   * - ``--datasets``
     - restrict to some of the runcard datasets


Outputs
-------

``nuclear_covmat.csv``
   The covariance matrix, indexed by (process group, dataset, data point) as
   ``fromfile_covmat`` expects. Data points are labelled by their index in the
   full commondata, so that the file can be used in fits with the same or
   tighter cuts: points of the fit missing in the file get zero nuclear
   uncertainty.

``nuclear_covmat_diagnostics.csv``
   For every point the reference and mean nuclear predictions, the relative
   shift and :math:`\sqrt{S_{ii}}` relative to the reference prediction.

``nuclear_covmat_setup.yaml``
   The PDF sets and the correlated blocks used, for book-keeping.

``nuclear_covmat_nuisances.csv`` (with ``--save-nuisances``)
   The vectors :math:`\beta` with :math:`S = \beta\beta^T`, e.g. to determine
   posterior nuisance parameters after the fit.


.. _nuclear-in-fit:

Using the matrix in a fit
-------------------------

Upload the file with :ref:`vp-upload <vpupload>` and add it to the
``theorycovmatconfig`` of the fit runcard, possibly together with other user
covariance matrices and with scale variations:

.. code:: yaml

   theorycovmatconfig:
     point_prescriptions: ["7 point"]
     user_covmat_path:
       - "<hash>/nuclear_covmat.csv"
       - "<hash>/other_covmat.csv"
     use_thcovmat_in_fitting: true
     use_thcovmat_in_sampling: true

See :doc:`../../tutorials/general_th_covmat` for details on user covariance
matrices.


Checks
------

The script stops with an error if

* a dataset contains ``NUCLEAR``/``DEUTERON`` systematics (double counting;
  override with ``--allow-double-counting``);
* a deuteron FK table is not invariant under a proton-neutron rotation, which
  means it does not implement the deuteron by isospin as assumed (adjust with
  ``--isospin-tol`` only for a known, understood violation);
* the target slot of a heavy-nuclear Drell-Yan table cannot be identified;
* the proton predictions do not reproduce ``validphys.convolution``.

