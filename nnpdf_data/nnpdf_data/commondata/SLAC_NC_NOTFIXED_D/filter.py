"""
Write the ``nucl`` variant of SLAC_NC_NOTFIXED_D_EM-F2: the ``legacy_dw`` 
variant without the DEUTERON uncertainties, which are accounted for by the 
nuclear theory covariance matrix. ``legacy_dw`` is used as a starting point, 
rather than ``legacy``, because its systematics (SLACNORM1, SLACRELNORM1) have 
the same names as in the ``legacy_dw`` variant of SLAC_NC_NOTFIXED_P_EM-F2, so 
that the proton-deuteron correlations are kept as in NNPDF4.0. The other files 
of this dataset are the legacy ones and are not produced by this filter.
"""

import pathlib

from nnpdf_data.filter_utils.utils import remove_uncertainties

HERE = pathlib.Path(__file__).parent

if __name__ == "__main__":
    remove_uncertainties(
        HERE / "uncertainties_legacy_dw_EM-F2.yaml",
        HERE / "uncertainties_nucl_EM-F2.yaml",
        drop=lambda t: t.startswith("DEUTERON"),
    )
