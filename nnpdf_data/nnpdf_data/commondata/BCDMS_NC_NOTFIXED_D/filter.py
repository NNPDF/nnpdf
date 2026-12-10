r"""
Implement BCDMS_NC_NOTFIXED_D_EM-F2-HEPDATA data form Hepdata reference. 
We use tables with R=R(QCD) and R=0, for the averaged values on $\sqrt{s}$.
The legacy implementation of BCDMS_NC_NOTFIXED_D is given by the not averaged 
$\sqrt{s}$ for R=0, so it has almost twice number of datapoints.
The filter also writes the ``nucl`` variant of EM-F2: the ``legacy_dw`` variant 
without the DEUTERON uncertainties, which are accounted for by the nuclear 
theory covariance matrix. ``legacy_dw`` is used as a starting point, rather 
than ``legacy``, because its systematics (BCDMSFB1, ..., BCDMSRELNORMTARGET1) 
have the same names as in the ``legacy_dw`` variant of 
BCDMS_NC_NOTFIXED_P_EM-F2, so that the proton-deuteron correlations are kept 
as in NNPDF4.0.
"""

import pathlib

import numpy as np
import pandas as pd
import yaml

from nnpdf_data.filter_utils.utils import check_xq2_degenearcy, remove_uncertainties

HERE = pathlib.Path(__file__).parent
VARIANTS = {"rqcd": (13, 23), "rzero": (2, 12)}

def read_tables(tables):
    """Parse Tables."""
    dfs = pd.DataFrame()
    for table_id in range(tables[0], tables[1] + 1):
        file = HERE / "rawdata" / f"Table{table_id}.csv"
        with open(file, "r", encoding="utf-8") as f:
            lines = f.readlines()
            df = pd.DataFrame(
                [l.split(",") for l in lines[12:-1]],
                columns=[
                    "Q2",
                    "F2",
                    "stat+",
                    "stat-",
                    "sys+",
                    "sys-",
                    "norm+",
                    "norm-",
                ],
            )
            df["x"] = float(lines[10].split(",")[1])
            if dfs.empty:
                dfs = df
            else:
                dfs = pd.concat([dfs, df], ignore_index=True)
    dfs["norm+"] = [float(x[:-1]) for x in dfs["norm+"]]
    dfs["norm-"] = [float(x[:-2]) for x in dfs["norm-"]]
    dfs = dfs.astype(float)
    dfs["norm+"] *= abs(dfs.F2)
    dfs["norm-"] *= abs(dfs.F2)

    check_xq2_degenearcy(dfs.Q2.values, dfs.x.values)
    return dfs.sort_values(["Q2", "x"])


def write_files(df, variant):
    """Write kinematics, central value and uncertainties files."""

    # Write central data
    data_central_yaml = {"data_central": [float(x) for x in df["F2"]]}
    with open(HERE / f"data_{variant}.yaml", "w", encoding="utf-8") as file:
        yaml.dump(data_central_yaml, file)

    # Write kin file
    kin = []
    for _, row in df.iterrows():
        kin_value = {
            "Q2": {
                "min": None,
                "mid": float(row.Q2),
                "max": None,
            },
            "x": {
                "min": None,
                "mid": float(row.x),
                "max": None,
            },
        }
        kin.append(kin_value)
    kinematics_yaml = {"bins": kin}
    with open(HERE / "kinematics_EM-F2-HEPDATA.yaml", "w", encoding="utf-8") as file:
        yaml.dump(kinematics_yaml, file, sort_keys=False)

    # loop on data points
    error_definition = {
        "stat": {
            "description": "statistical uncertainty",
            "treatment": "ADD",
            "type": "UNCORR",
        },
        "sys": {
            "description": "systematical uncertainty",
            "treatment": "MULT",
            "type": "CORR",
        },
        "norm": {
            "description": "normalization uncertainty",
            "treatment": "MULT",
            "type": "CORR",
        },
    }
    error = []
    for _, row in df.iterrows():
        e = {
            "stat": float(row["stat+"]),
            "sys": float(row["sys+"]),
            "norm": float(row["norm+"]),
        }
        error.append(e)

    uncertainties_yaml = {"definitions": error_definition, "bins": error}
    with open(HERE / f"uncertainties_{variant}.yaml", "w", encoding="utf-8") as file:
        yaml.dump(uncertainties_yaml, file, sort_keys=False)


if __name__ == "__main__":
    dfs = []
    for tables in VARIANTS.values():
        dfs.append(read_tables(tables))

    # check kinematic is the same for the 2 variants
    np.testing.assert_allclose(dfs[0].x, dfs[1].x)
    np.testing.assert_allclose(dfs[0].Q2, dfs[1].Q2)

    for df, variant in zip(dfs, VARIANTS):
        write_files(df, variant)

    # ``nucl`` variant of EM-F2: ``legacy_dw`` w/o the deuteron uncertainties
    remove_uncertainties(
        HERE / "uncertainties_legacy_dw_EM-F2.yaml",
        HERE / "uncertainties_nucl_EM-F2.yaml",
        drop=lambda t: t.startswith("DEUTERON"),
    )
        
