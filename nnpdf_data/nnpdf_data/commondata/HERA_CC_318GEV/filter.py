from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from copy import deepcopy

import pandas as pd

from nnpdf_data.filter_utils.hera_utils import commondata  # , covmat_is_close

M2W = 80.385**2
GF = 1.16638e-5
MULT_FAC = 1e12

@dataclass
class hera_commondata(commondata):
    def __init__(self, filename: str | PathLike, dataset_name: str, process: str, MW_dep: bool = False):
        # Read the data.
        file = Path(filename)
        df = pd.read_table(file, sep=r"\s+")

        # Kinematic quantieties.
        self.central_values = df["Sigma"].to_numpy()
        self.kinematics = df[["x", "Q2", "y"]].to_numpy()
        self.kinematic_quantities = ["x", "Q2", "y"]
        if MW_dep:
            rescaled_central_values = deepcopy(self.central_values)
            for i, k in enumerate(self.kinematics):
                rescaled_central_values[i] *= MULT_FAC*(GF / (1.0 + k[1]/M2W))**2
            self.central_values = rescaled_central_values

        # Statistical uncertainties.
        statistical_uncertainties = df["stat"].to_numpy(copy=True)
        for iunc, unc in enumerate(statistical_uncertainties):
            unc = self.central_values[iunc] * unc / 100
            statistical_uncertainties[iunc] = unc
        self.statistical_uncertainties = statistical_uncertainties

        # Systematic uncertainties.
        # remove the column containing the total uncertainty excluding
        # procedural uncertainties.
        df = df.drop(columns=["tot_noproc"])
        sys_uncert_col_names = list(df.columns.values)[5:]
        self.systematic_uncertainties = df[sys_uncert_col_names].to_numpy()
        systematic_uncertainties = df[sys_uncert_col_names].to_numpy()
        for iunc, unc in enumerate(systematic_uncertainties):
            unc = self.central_values[iunc] * unc / 100
            systematic_uncertainties[iunc] = unc
        self.systematic_uncertainties = systematic_uncertainties

        # All uncertainties are treated as multiplicative.
        systypes = []
        for name in sys_uncert_col_names:
            if name == "uncor":
                systypes.append(("MULT", "UNCORR"))
            else:
                systypes.append(("MULT", f"HC_{name}"))
        self.systypes = systypes
        self.process = process
        self.dataset_name = dataset_name


def main():
    # Reduced cross section
    hera_em = hera_commondata("./rawdata/HERA1+2_CCem.dat", "HERACOMBCCEM", "DIS_CC")
    hera_em.write_new_commondata(
        Path("data_EM-SIGMARED.yaml"),
        Path("kinematics_EM-SIGMARED.yaml"),
        Path("uncertainties_EM-SIGMARED.yaml"),
    )
    hera_ep = hera_commondata("./rawdata/HERA1+2_CCep.dat", "HERACOMBCCEP", "DIS_CC")
    hera_ep.write_new_commondata(
        Path("data_EP-SIGMARED.yaml"),
        Path("kinematics_EP-SIGMARED.yaml"),
        Path("uncertainties_EP-SIGMARED.yaml"),
    )
    # Cross section with MW dependence
    hera_em = hera_commondata("./rawdata/HERA1+2_CCem.dat", "HERACOMBCCEM", "DIS_CC", MW_dep=True)
    hera_em.write_new_commondata(
        Path("data_EM-SIGMA.yaml"),
        Path("kinematics_EM-SIGMARED.yaml"),
        Path("uncertainties_EM-SIGMA.yaml"),
    )
    hera_ep = hera_commondata("./rawdata/HERA1+2_CCep.dat", "HERACOMBCCEP", "DIS_CC", MW_dep=True)
    hera_ep.write_new_commondata(
        Path("data_EP-SIGMA.yaml"),
        Path("kinematics_EP-SIGMARED.yaml"),
        Path("uncertainties_EP-SIGMA.yaml"),
    )


if __name__ == "__main__":
    main()
