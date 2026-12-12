.. _th_parameter_definitions:

Theory parameter definitions
============================

Table describing the variables used to specify theory choices in :code:`nnpdf`. Here they are shown
directly as the fields of the runcards in :code:`theory_cards`.
The `Type` column refers directly to data type of the field.

.. csv-table::
   :file: ../theory_params.csv
   :header-rows: 1

QED coupling
------------

The parameter :code:`alphaqed` is the running QED coupling in the :math:`\overline{\rm MS}` scheme,
:math:`\alpha_{\rm em}(Q_{\rm ref})`. It is the starting value of the running of
:math:`\alpha_{\rm em}(\mu)` in the QED evolution of the PDFs (EKO) and in the computation of the
photon PDF (FiatLux).

:code:`alphaqed` is *not* the coupling used in the computation of the hard cross sections.
These are computed (with :code:`pinefarm`) in the :math:`G_\mu` scheme, where the electroweak
coupling is fixed and derived from :code:`GF`, :code:`MW` and :code:`MZ`,

.. math::

   \alpha_{G_\mu} = \frac{\sqrt{2}}{\pi} G_F M_W^2 \left(1 - \frac{M_W^2}{M_Z^2}\right) \, .

This coupling does not run, and it differs from the running coupling at :math:`M_Z` by about 3%.
As a safeguard, a theory with :code:`QED > 0` whose :code:`alphaqed` is within 0.1% of
:math:`\alpha_{G_\mu}` is rejected, unless its ID is listed in :code:`THEORIES_SKIP_QED_CHECK`
(in :code:`nnpdf_data/theory.py`), which is reserved for existing theories that must remain loadable.
