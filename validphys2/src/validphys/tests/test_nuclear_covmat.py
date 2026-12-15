"""
Tests for :py:mod:`validphys.theorycovariance.nuclear_covmat`.

The tests are synthetic and need neither theory files nor LHAPDF: fake FK tables
and PDF grids are fed to the real convolution kernels of ``validphys.convolution``,
and the resulting covariance matrix is compared with an independent numpy
computation. The fake FK tables are built such that

* deuteron tables are exactly isoscalar (no weight on V3/T3), proton tables are not;
* in heavy-nuclear Drell-Yan the target sits in slot 2, and the slot is detected;
* in deuteron Drell-Yan the deuteron replica goes in both slots of the numerator
  and the proton denominator is fixed.

Finally, the CSV file is read back with ``fromfile_covmat``, as ``vp-setupfit`` does.
"""

import types

import numpy as np
import pandas as pd
import pytest
import yaml

from validphys import convolution
from validphys.convolution import FK_FLAVOURS, OP
from validphys.theorycovariance import nuclear_covmat as nc
from validphys.theorycovariance.construction import fromfile_covmat

NF = len(FK_FLAVOURS)
NX = 6
XGRID = np.linspace(0.05, 0.6, NX)
NREP = 40
NDREP = 30
ISO = np.array([-1.0 if str(f) in ("V3", "T3") else 1.0 for f in FK_FLAVOURS])
HEAVY = ("Pb208", "Fe56", "Cu64")
# the script's default PDFs, and alternative ones passed explicitly on the command line
PROTON = nc.DEFAULT_PROTON_PDF
DEUTERON_FIT = nc.DEFAULT_DEUTERON_PDF
DEUTERON_REF = nc.DEFAULT_DEUTERON_REFERENCE
ALT_PROTON, ALT_DEUTERON_FIT, ALT_DEUTERON_REF = "alt_proton", "alt_deuteron_fit", "alt_proton_fit"


# --------------------------------------------------------------------------- #
#  Fake PDFs: arrays (nmembers, 14, nx, 1), member 0 = average                 #
# --------------------------------------------------------------------------- #


def _with_mean(reps):
    return np.concatenate([reps.mean(axis=0, keepdims=True), reps], axis=0)


def _make_pdfs():
    rng = np.random.default_rng(1)
    p0 = rng.uniform(0.5, 1.5, size=(1, NF, NX, 1))
    common = p0 * (1 + 0.03 * rng.normal(size=(NREP, NF, NX, 1)))  # shared nNNPDF replicas

    def bound(scale):
        return common * (1 + 0.5 * scale + scale * rng.normal(size=(NREP, NF, NX, 1)))

    def fit(n, scale):
        return _with_mean(p0 * (1 + scale * rng.normal(size=(n, NF, NX, 1))))

    return {
        PROTON: _with_mean(common),
        ALT_PROTON: fit(NREP, 0.02),
        f"{nc.DEFAULT_NPDF_FAMILY}_p_Pb208": _with_mean(bound(0.05)),
        f"{nc.DEFAULT_NPDF_FAMILY}_p_Fe56": _with_mean(bound(0.08)),
        f"{nc.DEFAULT_NPDF_FAMILY}_p_Cu64": _with_mean(bound(0.03)),        
        DEUTERON_FIT: fit(NDREP, 0.01),
        DEUTERON_REF: fit(NDREP, 0.01),
        ALT_DEUTERON_FIT: fit(NDREP, 0.015),
        ALT_DEUTERON_REF: fit(NDREP, 0.01),
    }


PDFS = _make_pdfs()


class FakePDF:
    def __init__(self, key):
        self.key = key

    def __repr__(self):
        return f"FakePDF({self.key})"


def fake_grid(pdf, fk, central=False):
    g = PDFS[pdf.key]
    return g[:1] if central else g


# --------------------------------------------------------------------------- #
#  Fake FK tables and datasets                                                #
# --------------------------------------------------------------------------- #


def dis_fk(rng, ndata, isoscalar):
    w = rng.uniform(0.1, 1.0, size=(ndata, NX, NF))
    if isoscalar:
        w[:, :, ISO < 0] = 0.0
    idx = pd.MultiIndex.from_product([range(ndata), range(NX)])
    sigma = pd.DataFrame(w.reshape(ndata * NX, NF), index=idx, columns=np.arange(NF))
    return types.SimpleNamespace(
        hadronic=False, xgrid=XGRID, Q0=1.65, sigma=sigma, legacy=False,
        data_index=pd.Index(range(ndata)), w=w,
    )


def had_fk(rng, ndata, iso_slot):
    """``iso_slot``: None (pp), 1 or 2 (the slot that is isoscalar, i.e. a deuteron)."""
    a, b = np.indices((NF, NF))
    a, b = a.ravel(), b.ravel()
    keep = np.ones(NF * NF, bool)
    if iso_slot == 1:
        keep &= ISO[a] > 0
    if iso_slot == 2:
        keep &= ISO[b] > 0
    ch = np.sort(rng.choice(np.nonzero(keep)[0], size=60, replace=False))
    w = rng.uniform(0.1, 1.0, size=(ndata, NX, NX, len(ch)))
    idx = pd.MultiIndex.from_product([range(ndata), range(NX), range(NX)])
    sigma = pd.DataFrame(w.reshape(-1, len(ch)), index=idx, columns=ch)
    return types.SimpleNamespace(
        hadronic=True, xgrid=XGRID, Q0=5.0, sigma=sigma, legacy=False,
        data_index=pd.Index(range(ndata)), w=w, ch=ch,
    )


def heavy_dy_fk(rng, ndata):
    """Cu target in slot 2: rotating slot 2 changes the result much less than slot 1."""
    fk = had_fk(rng, ndata, None)
    a, b = np.indices((NF, NF))
    b = b.ravel()[fk.ch]
    fk.w[..., ISO[b] < 0] *= 0.05
    fk.sigma.loc[:, :] = fk.w.reshape(-1, len(fk.ch))
    return fk


class FKSpec:
    def __init__(self, name, fk):
        self.fkpath = (f"/theory/fastkernel/{name}.pineappl.lz4",)
        self.fk = fk

    def load_with_cuts(self, cuts):
        return self.fk


class Cuts:
    def __init__(self, ids):
        self.ids = np.array(ids)

    def load(self):
        return self.ids


class Commondata:
    def __init__(self, ndata, process, nuclear_sys=False):
        self.ndata, self.process = ndata, process
        names = ["CORR", "UNCORR"] + (["NUCLEAR00001"] if nuclear_sys else [])
        self._tab = pd.DataFrame({"name": names})

    def load(self):
        return types.SimpleNamespace(systype_table=self._tab)


def make_datasets():
    rng = np.random.default_rng(2)
    spec = {
        "CHORUS_CC_NOTFIXED_PB_NU-SIGMARED": (
            "NULL", [("CHORUS_CC_NU_PB_SIGMARED", dis_fk(rng, 7, False))], 10, [0, 1, 2, 4, 5, 8, 9], "DIS CC"),
        "CHORUS_CC_NOTFIXED_PB_NB-SIGMARED": (
            "NULL", [("CHORUS_CC_NB_PB_SIGMARED", dis_fk(rng, 5, False))], 6, [0, 1, 2, 3, 5], "DIS CC"),
        "NUTEV_CC_NOTFIXED_FE_NU-SIGMARED": (
            "NULL", [("NUTEV_CC_NU_FE_SIGMARED", dis_fk(rng, 4, False))], 4, range(4), "DIS CC"),
        "DYE605_Z0_38P8GEV_DW_PXSEC": (
            "NULL", [("DYE605", heavy_dy_fk(rng, 5))], 8, [0, 2, 3, 5, 7], "DY NC"),
        "BCDMS_NC_NOTFIXED_D_EM-F2": (
            "NULL", [("BCDMS_NC_100GEV_EM_D_F2", dis_fk(rng, 6, True))], 6, range(6), "DIS NC"),
        "NMC_NC_NOTFIXED_EM-F2": (
            "RATIO", [("NMC_NC_EM_D_F2", dis_fk(rng, 5, True)), ("NMC_NC_EM_P_F2", dis_fk(rng, 5, False))],
            5, range(5), "DIS NC"),
        "DYE866_Z0_800GEV_DW_RATIO_PDXSECRATIO": (
            "ratio", [("DYE866R_D", had_fk(rng, 3, 2)), ("DYE866R_P", had_fk(rng, 3, None))],
            3, range(3), "DY NC"),
        # not affected by nuclear effects: must be ignored
        "HERA_NC_318GEV_EP-SIGMARED": (
            "NULL", [("HERA", dis_fk(rng, 3, False))], 3, range(3), "DIS NC"),
    }
    return {
        name: types.SimpleNamespace(
            name=name, op=op, fkspecs=[FKSpec(n, f) for n, f in fks],
            cuts=Cuts(ids), commondata=Commondata(ndata, process),
        )
        for name, (op, fks, ndata, ids, process) in spec.items()
    }


RUNCARD = """
dataset_inputs:
- {dataset: CHORUS_CC_NOTFIXED_PB_NU-SIGMARED, variant: legacy}
- {dataset: HERA_NC_318GEV_EP-SIGMARED}
- {dataset: NMC_NC_NOTFIXED_EM-F2, variant: legacy}
- {dataset: DYE605_Z0_38P8GEV_DW_PXSEC, variant: nonuclear}
- {dataset: CHORUS_CC_NOTFIXED_PB_NB-SIGMARED, variant: legacy}
- {dataset: BCDMS_NC_NOTFIXED_D_EM-F2, variant: legacy}
- {dataset: NUTEV_CC_NOTFIXED_FE_NU-SIGMARED, variant: legacy}
- {dataset: DYE866_Z0_800GEV_DW_RATIO_PDXSECRATIO, variant: nonuclear}
datacuts: {q2min: 3.49, w2min: 12.5}
theory: {theoryid: 41_000_000}
"""


# --------------------------------------------------------------------------- #
#  Independent reference implementation                                       #
# --------------------------------------------------------------------------- #


def ref_dis(fk, g):
    return np.einsum("dxf,mfx->dm", fk.w, g[..., 0])


def ref_had(fk, g1, g2):
    a, b = np.indices((NF, NF))
    a, b = a.ravel()[fk.ch], b.ravel()[fk.ch]
    n = max(len(g1), len(g2))
    g1 = np.broadcast_to(g1, (n,) + g1.shape[1:])
    g2 = np.broadcast_to(g2, (n,) + g2.shape[1:])
    return np.einsum("dxyc,mcx,mcy->dm", fk.w, g1[..., 0][:, a, :], g2[..., 0][:, b, :])


def ref_central(ds, pdf):
    g = PDFS[pdf.key][:1]
    vals = [ref_dis(s.fk, g) if not s.fk.hadronic else ref_had(s.fk, g, g) for s in ds.fkspecs]
    return pd.DataFrame(np.asarray(OP[ds.op.upper()](*vals)))


def expected_delta(ds, nucleus, proton, dpdf, dref):
    npdf, ref = (dpdf, dref) if nucleus == "D2" else (f"{nc.DEFAULT_NPDF_FAMILY}_p_{nucleus}", proton)
    gn, gr = PDFS[npdf], PDFS[ref][:1]
    fks = [s.fk for s in ds.fkspecs]
    if ds.name.startswith("DYE605"):  # free proton beam (slot 1), Cu target (slot 2)
        tn, tp = ref_had(fks[0], gr, gn), ref_had(fks[0], gr, gr)
    elif ds.name.startswith("DYE866"):  # deuteron replica in both slots, pp denominator fixed
        tn = ref_had(fks[0], gn, gn) / ref_had(fks[1], gr, gr)
        tp = ref_had(fks[0], gr, gr) / ref_had(fks[1], gr, gr)
    elif ds.name.startswith("NMC"):
        tn = ref_dis(fks[0], gn) / ref_dis(fks[1], gr)
        tp = ref_dis(fks[0], gr) / ref_dis(fks[1], gr)
    else:
        tn, tp = ref_dis(fks[0], gn), ref_dis(fks[0], gr)
    return tn[:, 1:] - tp


def expected_cov(datasets, proton, dpdf, dref):
    order = [*HEAVY, "D2"]
    names = [d["dataset"] for d in yaml.safe_load(RUNCARD)["dataset_inputs"] if d["dataset"] in nc.DATASET_TARGETS]
    names = sorted(names, key=lambda n: order.index(nc.DATASET_TARGETS[n]))
    nucs = np.concatenate([[nc.DATASET_TARGETS[n]] * len(datasets[n].cuts.ids) for n in names])
    cov = np.zeros((len(nucs), len(nucs)))
    for block in (HEAVY, ("D2",)):  # heavy nuclei correlated together, deuteron apart
        deltas = [
            expected_delta(datasets[n], nc.DATASET_TARGETS[n], proton, dpdf, dref)
            for n in names
            if nc.DATASET_TARGETS[n] in block
        ]
        d = np.concatenate(deltas)
        sel = np.isin(nucs, block)
        cov[np.ix_(sel, sel)] = d @ d.T / d.shape[1]
    return cov, names


# --------------------------------------------------------------------------- #
#  Fixture                                                                    #
# --------------------------------------------------------------------------- #

@pytest.fixture
def env(tmp_path, monkeypatch):
    datasets = make_datasets()
    monkeypatch.setattr(nc, "grid", fake_grid)
    monkeypatch.setattr(nc, "load_pdf", lambda name, family, download: FakePDF(name))
    monkeypatch.setattr(convolution, "central_predictions", ref_central)
    monkeypatch.setattr(
        "validphys.api.API",
        types.SimpleNamespace(dataset=lambda dataset_input, theoryid, **kw: datasets[dataset_input["dataset"]]),
    )
    monkeypatch.setattr(
        "validphys.plotoptions.core.get_info",
        lambda cd: types.SimpleNamespace(nnpdf31_process=cd.process),
    )
    runcard = tmp_path / "fit.yml"
    runcard.write_text(RUNCARD)
    out = tmp_path / "nuclear_covmat.csv"

    def run(*extra):
        nc.main(["--runcard", str(runcard), "--output", str(out), "--save-nuisances", *extra])
        df = pd.read_csv(out, index_col=[0, 1, 2], header=[0, 1, 2], sep="\t")
        df.columns = df.index  # as fromfile_covmat does
        return df

    return types.SimpleNamespace(datasets=datasets, run=run, out=out, tmp_path=tmp_path)


# --------------------------------------------------------------------------- #
#  Tests                                                                      #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "args, proton, dpdf, dref",
    [
        ([], PROTON, DEUTERON_FIT, DEUTERON_REF),  # defaults
        (
            ["--proton-pdf", ALT_PROTON, "--deuteron-pdf", ALT_DEUTERON_FIT,
             "--deuteron-reference", ALT_DEUTERON_REF],
            ALT_PROTON, ALT_DEUTERON_FIT, ALT_DEUTERON_REF,
        ),
    ],
    ids=["defaults", "explicit"],
)
def test_covmat_matches_reference(env, args, proton, dpdf, dref):
    df = env.run(*args)
    expected, names = expected_cov(env.datasets, proton, dpdf, dref)
    assert list(dict.fromkeys(df.index.get_level_values("dataset"))) == names
    np.testing.assert_allclose(df.to_numpy(), expected, rtol=1e-9, atol=1e-10 * np.abs(expected).max())

    beta = pd.read_csv(env.tmp_path / "nuclear_covmat_nuisances.csv", index_col=[0, 1, 2], sep="\t")
    np.testing.assert_allclose(beta.to_numpy() @ beta.to_numpy().T, df.to_numpy(), rtol=1e-12, atol=1e-15)


def test_correlation_blocks(env):
    df = env.run()
    names = df.index.get_level_values("dataset")
    heavy = names.isin([d for d, t in nc.DATASET_TARGETS.items() if t in HEAVY])
    assert np.all(df.to_numpy()[np.ix_(heavy, ~heavy)] == 0)
    chorus, nutev = names.str.startswith("CHORUS"), names.str.startswith("NUTEV")
    assert np.all(df.to_numpy()[np.ix_(chorus, nutev)] != 0)
    setup = yaml.safe_load((env.tmp_path / "nuclear_covmat_setup.yaml").read_text())
    assert setup["correlated_blocks"] == ["Pb208+Fe56+Cu64", "D2"]
    assert setup["nuclei"]["D2"] == {"pdf": DEUTERON_FIT, "reference": DEUTERON_REF}
    assert setup["nuclei"]["Pb208"] == {"pdf": f"{nc.DEFAULT_NPDF_FAMILY}_p_Pb208", "reference": PROTON}


def test_cut_indices_and_diagnostics(env):
    df = env.run()
    ids = df.xs("CHORUS_CC_NOTFIXED_PB_NU-SIGMARED", level="dataset").index.get_level_values("id")
    assert ids.tolist() == [0, 1, 2, 4, 5, 8, 9]
    diag = pd.read_csv(env.tmp_path / "nuclear_covmat_diagnostics.csv")
    assert len(diag) == len(df)


def test_read_back_with_fromfile_covmat(env):
    df = env.run()
    # the fit uses stricter cuts on CHORUS nu and contains HERA, which is not in the file
    groups = {}
    for name, ds in env.datasets.items():
        ids = ds.cuts.ids[:-1] if name.startswith("CHORUS_CC_NOTFIXED_PB_NU") else ds.cuts.ids
        groups.setdefault(ds.commondata.process, []).append(types.SimpleNamespace(name=name, cuts=Cuts(ids)))
    gdbp = [types.SimpleNamespace(name=g, datasets=v) for g, v in groups.items()]
    procs_index = pd.MultiIndex.from_tuples(
        [(g.name, d.name, int(i)) for g in gdbp for d in g.datasets for i in d.cuts.load()],
        names=["group", "dataset", "id"],
    )
    full = fromfile_covmat(env.out, gdbp, procs_index)
    assert full.shape == (len(procs_index),) * 2
    assert not full.isna().any().any()
    common = df.index.intersection(full.index)
    np.testing.assert_allclose(full.loc[common, common].to_numpy(), df.loc[common, common].to_numpy(), rtol=1e-12)
    assert (full.xs("HERA_NC_318GEV_EP-SIGMARED", level="dataset").to_numpy() == 0).all()


def test_double_counting_is_detected(env):
    env.datasets["NUTEV_CC_NOTFIXED_FE_NU-SIGMARED"].commondata = Commondata(4, "DIS CC", nuclear_sys=True)
    with pytest.raises(SystemExit, match="double count"):
        env.run()
    env.run("--allow-double-counting")


def test_non_isoscalar_deuteron_dis_table(env):
    env.datasets["BCDMS_NC_NOTFIXED_D_EM-F2"].fkspecs[0].fk = dis_fk(np.random.default_rng(3), 6, False)
    with pytest.raises(RuntimeError, match="not isoscalar"):
        env.run()


def test_non_isoscalar_deuteron_dy_table_and_tolerance(env):
    env.datasets["DYE866_Z0_800GEV_DW_RATIO_PDXSECRATIO"].fkspecs[0].fk = had_fk(np.random.default_rng(3), 3, None)
    with pytest.raises(RuntimeError, match="no isoscalar slot"):
        env.run()
    env.run("--isospin-tol", "10")
