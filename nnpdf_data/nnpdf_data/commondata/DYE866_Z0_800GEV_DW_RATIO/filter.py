from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from nnpdf_data.filter_utils.hera_utils import commondata
from nnpdf_data.filter_utils.utils import prettify_float

yaml.add_representer(float, prettify_float)


def readdata() -> pd.DataFrame:
    col_names = ["x2", "xlow", "xhigh", "xf", "pt", "M", "sig", "errp", "errm"]
    table_path = Path("./rawdata/table11.csv")
    df = pd.read_csv(table_path, header=12, names=col_names, nrows=15)
    return df


def nuclear_uncert_dw(tableN: Path, tablep: Path):
    dfN = pd.read_table(tableN)
    dfp = pd.read_table(tablep)
    return dfN, dfp


@dataclass
class E866_DW_RATIO_commondata(commondata):
    def __init__(self, data: pd.DataFrame, dataset_name: str, process: str, nuclear: bool = True):    

        # Kinematic quantities.
        self.central_values = data["sig"].astype(float).to_numpy()
        x2 = 0.5 * (data["xhigh"] + data["xlow"])
        x1 = data["xf"] + data["x2"]
        s = x2 / x2 * 38.8 * 38.8
        tau = data["M"] ** 2 / 38.8**2
        y = np.log((data["M"] / np.sqrt(s)) / data["x2"])
        kin = pd.concat([y, data["M"] ** 2, np.sqrt(s)], axis=1)
        kin = kin.set_axis(["y", "M2", "s"], axis=1)
        self.kinematics = kin.astype(float).to_numpy()
        self.kinematic_quantities = ["y", "M2", "sqrts"]

        # Statistical uncertainties.
        self.statistical_uncertainties = data["errp"].astype(float).to_numpy()

        # Systematic uncertainties. Taken from Phys. Rev. D. Vol. 64, 052002 table 10
        syst = 0.97 / 100
        syst = pd.DataFrame(syst * data["sig"])
        systypes = [("ADD", "CORR")]

        # Compute the point-to-point deuteron uncertainties (not in the ``nucl`` variant)
        if nuclear:
            nrep = 100
            norm = np.sqrt(nrep)
            dfN, dfp = nuclear_uncert_dw(
                Path("rawdata/nuclear_ite/output/tables/group_result_table.csv"),
                Path("rawdata/proton_ite/output/tables/group_result_table.csv"),
            )
            for rep in range(1, nrep + 1):
                Delta = (dfN[f"rep_{rep:05d}"] - dfp["theory_central"]) / norm
                syst[f"DEUTERON{rep:03d}"] = Delta
                systypes.append(("ADD", f"DEUTERON{rep:03d}"))

        self.systematic_uncertainties = syst.astype(float).to_numpy()
        self.systypes = systypes
        self.process = process
        self.dataset_name = dataset_name


def main():
    data = readdata()
    #  Default variant, with the deuteron uncertainties.
    DYE866 = E866_DW_RATIO_commondata(data, "DYE866_Z0_DW_RATIO", "Z0")
    DYE866.write_new_commondata(
        Path("data.yaml"), Path("kinematics.yaml"), Path("uncertainties.yaml")
    )
    # ``nucl`` variant, without the deuteron uncertainties, which are accounted for
    # by the nuclear theory covariance matrix.
    DYE866_nucl = E866_DW_RATIO_commondata(data, "DYE866_Z0_DW_RATIO", "Z0", nuclear=False)
    DYE866_nucl.write_new_commondata(
        Path("data.yaml"), Path("kinematics.yaml"), Path("uncertainties_nucl.yaml")
    )

if __name__ == "__main__":
    main()
