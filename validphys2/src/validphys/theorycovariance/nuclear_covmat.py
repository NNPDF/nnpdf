#!/usr/bin/env python
"""
nuclear_covmat.py
=================

Stand-alone construction of the nuclear theory covariance matrix for data taken on
heavy nuclei and on deuterium, following the NNPDF4.0 procedure:

* heavy nuclei (CHORUS Pb, NuTeV Fe, E605 Cu): nuclear PDF replicas from nNNPDF3.0;
* deuterium (SLAC, BCDMS, NMC d/p, E866, E906): replicas of a self-determined
  deuteron PDF set (fit to deuteron data, as in NNPDF4.0).

The output is meant to be passed to an n3fit runcard as an external user covmat::

    theorycovmatconfig:
      user_covmat_path: [<hash>/nuclear_covmat.csv, ...]
      use_thcovmat_in_fitting: true
      use_thcovmat_in_sampling: true

Definition (Ball, Nocera, Pearson, arXiv:1812.09074, Eqs. 5-6)
---------------------------------------------------------------
For every data point ``i`` on target ``N`` and every replica ``n`` of the PDF set
chosen for that target

    Delta_i^(n) = T_i^N[f_N^(n)] - T_i^N[f_p]                                (Eq. 6)
    S_ij        = 1/N_rep sum_n Delta_i^(n) Delta_j^(n) = (beta beta^T)_ij    (Eq. 5)

with ``f_p`` the central member of the reference proton PDF and
``beta = Delta / sqrt(N_rep)``.

Correlations (as in NNPDF4.0)
-----------------------------
* all heavy-nuclear points (Pb, Fe, Cu) are correlated with each other, through the
  common nNNPDF3.0 replica index;
* all deuteron points are correlated with each other, through the common replica
  index of the deuteron PDF;
* heavy-nuclear and deuteron points are uncorrelated (independent PDF sets).

How predictions are computed
----------------------------
* The FK tables of nuclear targets take a *proton* PDF and apply the isospin
  rotation internally. The nuclear replicas must therefore be bound-proton sets
  (``nNNPDF30_nlo_as_0118_p_Pb208`` etc., not the ``A208_Z82`` average-nucleon
  sets), and the deuteron PDF must be in the same convention (as for a set fitted
  with the deuteron FK tables). Deuteron FK tables are checked to be isoscalar.
* Only FK tables of the nuclear target receive the nuclear PDF. Proton FK tables in
  ratios (NMC F2d/F2p, E866/E906 sigma_pd/2sigma_pp) always get the reference
  proton PDF, so the denominators are kept fixed.
* Heavy-nuclear Drell-Yan (E605 p-Cu): the beam is a free proton (reference PDF),
  the target gets the nNNPDF3.0 replicas. The target slot is detected from the
  isospin sensitivity of each slot, or fixed with ``--target-slot DATASET=1|2``.
* Deuteron Drell-Yan (numerator sigma_pd of E866/E906): as in NNPDF4.0, each
  replica of the deuteron PDF goes in *both* slots. The deuteron fit is
  determined this way: the fitted PDF is in the proton convention, the FK table
  builds the deuteron from it by isospin, and the same PDF provides the proton
  beam. Using it consistently here keeps the replica-by-replica correlation
  between beam and target that the fit relies on.
* Theory, cuts and C-factors are taken from the fit runcard; the reference proton
  predictions are cross-checked against ``validphys.convolution``.

Datasets must come in variants *without* the built-in NUCLEAR/DEUTERON systematics,
otherwise the uncertainty is double counted; the script stops if it finds them.

Usage
-----
    python nuclear_covmat.py --runcard my_fit.yml \\
        [--deuteron-pdf <deuteron fit>] [--deuteron-reference <proton fit>] \\
        [--proton-pdf <proton fit>] [--output nuclear_covmat.csv] \\
        [--save-nuisances] [--download]
"""

import argparse
from collections import defaultdict
import logging
import pathlib
import re
import sys

import numpy as np
import pandas as pd

log = logging.getLogger("nuclear_covmat")

# --------------------------------------------------------------------------- #
#  Configuration                                                              #
# --------------------------------------------------------------------------- #

#: Default PDF sets: nNNPDF3.0 with its own free proton for heavy nuclei, and the
#: NNPDF4.0 deuteron fit with the proton fit it was paired with for the deuteron
DEFAULT_NPDF_FAMILY = "nNNPDF30_nlo_as_0118"
DEFAULT_PROTON_PDF = "nNNPDF30_nlo_as_0118_p"
DEFAULT_DEUTERON_PDF = "210525-ern-002"
DEFAULT_DEUTERON_REFERENCE = "210219-01-rs-nnpdf40-baseline"

#: nNNPDF3.0 bound-proton suffix of every heavy nucleus
HEAVY_NUCLEI = {"Pb208": "p_Pb208", "Fe56": "p_Fe56", "Cu64": "p_Cu64"}
DEUTERON = "D2"

#: Datasets (new names) affected by nuclear effects and their target nucleus.
#: Datasets in the fit runcard that are not listed here are ignored.
DATASET_TARGETS = {
    # heavy nuclei
    "CHORUS_CC_NOTFIXED_PB_NU-SIGMARED": "Pb208",
    "CHORUS_CC_NOTFIXED_PB_NB-SIGMARED": "Pb208",
    "NUTEV_CC_NOTFIXED_FE_NU-SIGMARED": "Fe56",
    "NUTEV_CC_NOTFIXED_FE_NB-SIGMARED": "Fe56",
    "DYE605_Z0_38P8GEV_DW_PXSEC": "Cu64",
    # deuteron
    "SLAC_NC_NOTFIXED_D_EM-F2": DEUTERON,
    "BCDMS_NC_NOTFIXED_D_EM-F2": DEUTERON,
    "BCDMS_NC_NOTFIXED_D_EM-F2-HEPDATA": DEUTERON,
    "NMC_NC_NOTFIXED_D_EM-F2-HEPDATA": DEUTERON,
    "NMC_NC_NOTFIXED_EM-F2": DEUTERON,  # F2d / F2p
    "DYE866_Z0_800GEV_DW_RATIO_PDXSECRATIO": DEUTERON,  # sigma_pd / 2 sigma_pp
    "DYE906_Z0_120GEV_DW_PDXSECRATIO": DEUTERON,  # sigma_pd / 2 sigma_pp
}

#: In datasets made of several FK tables (ratios), tables whose name matches
#: these patterns are computed on a free proton or on the nucleus respectively.
PROTON_FK = re.compile(r"(?:^|_)P(?:_|$)")
NUCLEUS_FK = re.compile(r"(?:^|_)D(?:_|$)")

#: Systematics already encoding nuclear/deuteron uncertainties in commondata.
BUILTIN_NUCLEAR_SYS = re.compile(r"^(NUCLEAR|DEUTERON)")

NPDF_URL = "https://data.nnpdf.science/nNNPDF30/pdfs/releases/{family}/{name}.tar.gz"

#: Keys of a fit runcard (top level or inside ``datacuts``) that affect cuts.
CUT_KEYS = (
    "use_cuts",
    "q2min",
    "w2min",
    "maxTau",
    "filter_defaults",
    "filter_rules",
    "default_filter_rules",
    "added_filter_rules",
    "drop_internal_rules",
)

ISOSPIN_TOL = 1e-6  # relative change allowed for an isoscalar (deuteron) slot
SLOT_RATIO_MIN = 3.0  # beam slot must be this much more isospin-sensitive


# --------------------------------------------------------------------------- #
#  Low-level convolution helpers (re-use validphys' own kernels)              #
# --------------------------------------------------------------------------- #


def _vp():
    """Lazy imports, so that ``--help`` stays fast."""
    from validphys import convolution
    from validphys.pdfbases import evolution

    return convolution, evolution


def _flavour_tables():
    convolution, _ = _vp()
    names = [str(f) for f in convolution.FK_FLAVOURS]
    pos = {f: i for i, f in enumerate(names)}
    # u <-> d (proton -> neutron) flips the sign of the isotriplet combinations only
    iso = np.array([-1.0 if f in ("V3", "T3") else 1.0 for f in names])
    return convolution.FK_FLAVOURS, pos, iso


def grid(pdf, fk, central=False):
    """x*f(x, Q0) on the FK x-grid for all 14 evolution-basis flavours.

    Shape ``(nmembers, 14, nx, 1)``; ``central=True`` returns member 0 only.
    For Monte Carlo sets member 0 is the average and members 1..N the replicas.
    """
    _, evolution = _vp()
    flavours, _, _ = _flavour_tables()
    func = evolution.central_grid_values if central else evolution.grid_values
    return np.asarray(func(pdf, flavours, fk.xgrid, [fk.Q0]))


def _gv(arr):
    """Wrap a precomputed grid as the ``gvfunc`` interface validphys expects."""
    _, pos, _ = _flavour_tables()

    def gv(qmat, vmat, xmat):
        return arr[:, [pos[str(v)] for v in vmat], ...]

    return gv


def conv(fk, g1, g2=None, batch=50):
    """Convolute a loaded FK table with one grid (DIS) or two grids (hadronic).

    For hadronic tables a single-member grid is broadcast against the other one.
    Returns an array of shape ``(ndata, nmembers)``.
    """
    convolution, _ = _vp()
    if not fk.hadronic:
        if g2 is not None:
            raise ValueError("Two PDFs given for a DIS FK table")
        return convolution._gv_dis_predictions(fk, _gv(g1)).to_numpy()
    g2 = g1 if g2 is None else g2
    nmem = max(len(g1), len(g2))
    out = []
    for b0 in range(0, nmem, batch):
        b1 = min(nmem, b0 + batch)
        a1 = np.repeat(g1, b1 - b0, axis=0) if len(g1) == 1 else g1[b0:b1]
        a2 = np.repeat(g2, b1 - b0, axis=0) if len(g2) == 1 else g2[b0:b1]
        out.append(convolution._gv_hadron_predictions(fk, _gv(a1), _gv(a2)).to_numpy())
    return np.concatenate(out, axis=1)


def isospin_rotate(g):
    _, _, iso = _flavour_tables()
    return g * iso[None, :, None, None]


def rel_change(new, ref):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.abs(new - ref) / np.abs(ref)
    r = r[np.isfinite(r)]
    return float(r.max()) if r.size else 0.0


# --------------------------------------------------------------------------- #
#  Physics: predictions with proton and nuclear PDFs                          #
# --------------------------------------------------------------------------- #


def _fk_name(spec):
    """Name of an FK table operand (sub-tables joined by '+')."""
    paths = spec.fkpath if isinstance(spec.fkpath, (tuple, list)) else [spec.fkpath]
    return "+".join(pathlib.Path(p).name.split(".")[0].removeprefix("FK_") for p in paths)


def classify_fktables(ds, nucleus):
    """Return, for each FK table of ``ds``, either the nucleus or ``"p"``."""
    names = [_fk_name(fk) for fk in ds.fkspecs]
    if len(names) == 1 or ds.op.upper() == "NULL":
        return [nucleus] * len(names), names
    targets = []
    for n in names:
        is_p, is_n = bool(PROTON_FK.search(n)), bool(NUCLEUS_FK.search(n))
        if is_p == is_n:
            raise RuntimeError(
                f"Cannot tell whether FK table '{n}' of {ds.name} is on a proton or on "
                f"{nucleus}; please extend PROTON_FK / NUCLEUS_FK."
            )
        targets.append("p" if is_p else nucleus)
    if nucleus not in targets:
        raise RuntimeError(f"No FK table of {ds.name} was assigned to {nucleus}: {names}")
    return targets, names


def dataset_predictions(
    ds, nucleus, nuclear_pdf, reference_pdf, target_slot=None, checks=True, isospin_tol=None
):
    """Reference and nuclear predictions for ``ds``.

    ``reference_pdf`` (central member) is used for T^N[f_p], for proton FK tables of
    ratios and for the beam of heavy-nuclear Drell-Yan. In deuteron Drell-Yan the
    deuteron replica goes in both slots (see module docstring). Returns ``(T_ref, T_N, info)`` with ``T_ref`` of shape
    ``(ndata, 1)`` and ``T_N`` of shape ``(ndata, 1 + Nrep)`` (column 0 = member 0).
    """
    convolution, _ = _vp()
    isospin_tol = ISOSPIN_TOL if isospin_tol is None else isospin_tol
    targets, names = classify_fktables(ds, nucleus)
    pieces_p, pieces_n, info = [], [], []
    for fkspec, tgt, name in zip(ds.fkspecs, targets, names):
        fk = fkspec.load_with_cuts(ds.cuts)
        gp = grid(reference_pdf, fk, central=True)
        gp_iso = isospin_rotate(gp)
        record = {"fktable": name, "target": tgt}
        if not fk.hadronic:
            tp = conv(fk, gp)
            sens = rel_change(conv(fk, gp_iso), tp)
            record["isospin_sensitivity"] = sens
            if tgt == "p":
                tn = tp
            else:
                if checks and nucleus == DEUTERON and sens > isospin_tol:
                    raise RuntimeError(
                        f"{name}: deuteron FK table is not isoscalar (rel. change {sens:.2e} "
                        "under p<->n). The FK table does not seem to include the isospin "
                        "rotation, so bound-proton PDFs would give wrong results."
                    )
                tn = conv(fk, grid(nuclear_pdf, fk))
        else:
            tp = conv(fk, gp, gp)
            s1 = rel_change(conv(fk, gp_iso, gp), tp)
            s2 = rel_change(conv(fk, gp, gp_iso), tp)
            record["isospin_sensitivity"] = (s1, s2)
            if tgt == "p":
                tn = tp
            elif nucleus == DEUTERON:
                if checks and min(s1, s2) > isospin_tol:
                    raise RuntimeError(
                        f"{name}: no isoscalar slot found for a deuteron target "
                        f"(slot1={s1:.3e}, slot2={s2:.3e}). Check the FK table; use "
                        "--isospin-tol to accept a known, small violation."
                    )
                record["target_slot"] = "both (deuteron fit)"
                gn = grid(nuclear_pdf, fk)
                tn = conv(fk, gn, gn)  # same replica in both slots, as in the fit
            else:
                slot = target_slot
                if slot is None:
                    lo, hi = sorted((s1, s2))
                    if not (lo * SLOT_RATIO_MIN < hi):
                        raise RuntimeError(
                            f"{name}: cannot identify the nuclear-target slot from isospin "
                            f"sensitivities (slot1={s1:.3e}, slot2={s2:.3e}). Use "
                            f"--target-slot {ds.name}=1|2."
                        )
                    slot = 1 if s1 < s2 else 2
                record["target_slot"] = slot
                gn = grid(nuclear_pdf, fk)
                # beam = free proton (reference PDF), target = nucleus
                tn = conv(fk, gp, gn) if slot == 2 else conv(fk, gn, gp)
        pieces_p.append(tp)
        pieces_n.append(tn)
        info.append(record)

    op = convolution.OP[ds.op.upper()]
    t_p = np.asarray(op(*pieces_p))
    t_n = np.asarray(op(*pieces_n))

    if checks:
        ref = convolution.central_predictions(ds, reference_pdf).to_numpy()
        if ref.shape[0] != t_p.shape[0] or rel_change(t_p[:, :1], ref[:, :1]) > 1e-8:
            raise RuntimeError(
                f"{ds.name}: reference predictions do not reproduce validphys "
                "(convolution plumbing problem)"
            )
    return t_p, t_n, info


# --------------------------------------------------------------------------- #
#  Inputs                                                                     #
# --------------------------------------------------------------------------- #


def read_runcard(path):
    from validphys.utils import yaml_safe

    with open(path) as f:
        rc = yaml_safe.load(f)
    theoryid = rc["theory"]["theoryid"]
    datacuts = rc.get("datacuts", {}) or {}
    cut_kwargs = {}
    for key in CUT_KEYS:
        for source in (datacuts, rc):
            if source.get(key) is not None:
                cut_kwargs[key] = source[key]
                break
    cut_kwargs.setdefault("use_cuts", "internal")
    if cut_kwargs["use_cuts"] != "internal":
        raise ValueError("Only fits with `use_cuts: internal` are supported.")
    return rc, theoryid, cut_kwargs


def select_datasets(rc):
    from nnpdf_data import legacy_to_new_map

    selected = []
    for dsinput in rc.get("dataset_inputs", []):
        new_name, _ = legacy_to_new_map(dsinput["dataset"], dsinput.get("variant"))
        if new_name in DATASET_TARGETS:
            selected.append((dsinput, DATASET_TARGETS[new_name]))
    return selected


def load_pdf(name, family, download):
    """Load a PDF through validphys; nNNPDF sets can be downloaded on demand."""
    from validphys import lhaindex
    from validphys.loader import FallbackLoader, download_and_extract

    try:
        return FallbackLoader().check_pdf(name)
    except Exception as e:  # noqa: BLE001 - validphys raises several kinds
        if not (download and family and name.startswith(family)):
            raise RuntimeError(
                f"PDF set {name} not available ({e}). Install it in your LHAPDF path"
                + (" or re-run with --download." if family else ".")
            ) from e
    url = NPDF_URL.format(family=family, name=name)
    log.info("Downloading %s into %s", url, lhaindex.get_lha_datapath())
    download_and_extract(url, lhaindex.get_lha_datapath())
    return FallbackLoader().check_pdf(name)


# --------------------------------------------------------------------------- #
#  Build                                                                      #
# --------------------------------------------------------------------------- #


def build(args):
    from validphys.api import API
    from validphys.plotoptions.core import get_info

    rc, theoryid, cut_kwargs = read_runcard(args.runcard)
    selected = select_datasets(rc)
    if args.datasets:
        keep = set(args.datasets)
        selected = [(d, n) for d, n in selected if d["dataset"] in keep]
    if not selected:
        sys.exit("None of the datasets in the runcard is affected by nuclear effects.")
    slots = dict(s.split("=") for s in args.target_slot)

    # which PDFs for which target
    pdf_names = {nuc: (f"{args.npdf_family}_{sfx}", args.proton_pdf) for nuc, sfx in HEAVY_NUCLEI.items()}
    pdf_names[DEUTERON] = (args.deuteron_pdf, args.deuteron_reference or args.proton_pdf)
    if any(n == DEUTERON for _, n in selected) and not args.deuteron_pdf:
        sys.exit("The runcard contains deuteron data: please give --deuteron-pdf.")
    pdf_cache = {}

    def get_pdf(name):
        if name not in pdf_cache:
            family = args.npdf_family if name.startswith(args.npdf_family) else None
            pdf_cache[name] = load_pdf(name, family, args.download)
        return pdf_cache[name]

    double_counted = []
    for dsinput, _ in selected:
        ds = API.dataset(dataset_input=dsinput, theoryid=theoryid, **cut_kwargs)
        sysnames = ds.commondata.load().systype_table["name"].astype(str)
        if sysnames.str.match(BUILTIN_NUCLEAR_SYS).any():
            double_counted.append((ds.name, dsinput.get("variant")))
    if double_counted and not args.allow_double_counting:
        msg = "\n".join(f"  {n} (variant: {v})" for n, v in double_counted)
        sys.exit(
            "The following datasets already contain NUCLEAR/DEUTERON systematics in the "
            f"variant used in the runcard:\n{msg}\nAdding this covariance matrix would "
            "double count them. Use variants without these systematics, or pass "
            "--allow-double-counting."
        )

    rows, deltas, diag = [], defaultdict(list), []
    for dsinput, nucleus in selected:
        ds = API.dataset(dataset_input=dsinput, theoryid=theoryid, **cut_kwargs)
        npdf_name, ref_name = pdf_names[nucleus]
        slot = int(slots[ds.name]) if ds.name in slots else None
        log.info("%s on %s: nuclear PDF %s, reference %s", ds.name, nucleus, npdf_name, ref_name)
        t_p, t_n, info = dataset_predictions(
            ds, nucleus, get_pdf(npdf_name), get_pdf(ref_name), slot, not args.skip_checks,
            args.isospin_tol,
        )
        reps = t_n[:, 1:]
        if args.max_replicas:
            reps = reps[:, : args.max_replicas]
        delta = reps - t_p  # Eq. (6)
        deltas[nucleus].append(delta)

        group = str(get_info(ds.commondata).nnpdf31_process)
        ids = ds.cuts.load()
        ids = np.arange(ds.commondata.ndata) if ids is None else np.asarray(ids)
        if len(ids) != len(t_p):
            raise RuntimeError(f"{ds.name}: {len(ids)} cut points but {len(t_p)} predictions")
        mean_n = reps.mean(axis=1)
        for k, i in enumerate(ids):
            rows.append((group, ds.name, int(i)))
            diag.append(
                {
                    "group": group,
                    "dataset": ds.name,
                    "id": int(i),
                    "nucleus": nucleus,
                    "T_reference": t_p[k, 0],
                    "T_nuclear_mean": mean_n[k],
                    "shift_rel": (mean_n[k] - t_p[k, 0]) / t_p[k, 0],
                    "sqrtS_rel": np.sqrt(np.mean(delta[k] ** 2)) / abs(t_p[k, 0]),
                }
            )
        for rec in info:
            log.info("   %s", rec)
        d = pd.DataFrame(diag[-len(ids) :])
        log.info(
            "   <T_N/T_ref - 1> = %+.4f, median sqrt(S_ii)/T_ref = %.4f (%d points, %d replicas)",
            d.shift_rel.mean(),
            d.sqrtS_rel.median(),
            len(ids),
            reps.shape[1],
        )

    # ---- nuisance vectors: one block for heavy nuclei, one for the deuteron ---- #
    order = [nuc for nuc in (*HEAVY_NUCLEI, DEUTERON) if nuc in deltas]
    blocks = {nuc: np.concatenate(deltas[nuc], axis=0) for nuc in order}
    groups = [g for g in ([n for n in order if n in HEAVY_NUCLEI], [n for n in order if n == DEUTERON]) if g]
    for g in groups:
        if len({blocks[n].shape[1] for n in g}) > 1:
            raise RuntimeError(f"Nuclei {g} have different numbers of replicas.")

    ndat = sum(len(b) for b in blocks.values())
    offsets = np.cumsum([0] + [len(blocks[n]) for n in order])
    start_of = dict(zip(order, offsets[:-1]))
    beta_cols, beta_names = [], []
    for g in groups:
        nrep = blocks[g[0]].shape[1]
        col = np.zeros((ndat, nrep))
        for n in g:
            col[start_of[n] : start_of[n] + len(blocks[n])] = blocks[n] / np.sqrt(nrep)
        beta_cols.append(col)
        label = "heavy" if g[0] in HEAVY_NUCLEI else "deuteron"
        beta_names += [f"{label}:{r + 1}" for r in range(nrep)]
    beta = np.concatenate(beta_cols, axis=1)
    cov = beta @ beta.T  # Eq. (5)

    # rows were accumulated in runcard order; reorder them to match the blocks
    diag_df = pd.DataFrame(diag)
    diag_df["_order"] = diag_df.nucleus.map({n: i for i, n in enumerate(order)})
    perm = np.argsort(diag_df["_order"].to_numpy(), kind="stable")
    rows = [rows[i] for i in perm]
    diag_df = diag_df.iloc[perm].drop(columns="_order").reset_index(drop=True)

    index = pd.MultiIndex.from_tuples(rows, names=["group", "dataset", "id"])
    covdf = pd.DataFrame(cov, index=index, columns=index)
    if covdf.index.duplicated().any():
        raise RuntimeError("Duplicated data points: a dataset appears twice in the runcard?")

    eig = np.linalg.eigvalsh(cov)
    log.info(
        "S: %d x %d, eigenvalues in [%.3e, %.3e], numerical rank %d",
        *cov.shape,
        eig.min(),
        eig.max(),
        int((eig > eig.max() * 1e-12).sum()),
    )
    out = pathlib.Path(args.output)
    covdf.to_csv(out, sep="\t", na_rep="nan")
    diag_path = out.with_name(out.stem + "_diagnostics.csv")
    diag_df.to_csv(diag_path, index=False)
    written = [out, diag_path]
    if args.save_nuisances:
        nuis_path = out.with_name(out.stem + "_nuisances.csv")
        pd.DataFrame(beta, index=index, columns=beta_names).to_csv(nuis_path, sep="\t")
        written.append(nuis_path)

    import yaml

    setup_path = out.with_name(out.stem + "_setup.yaml")
    setup_path.write_text(
        yaml.safe_dump(
            {
                "runcard": str(args.runcard),
                "correlated_blocks": ["+".join(g) for g in groups],
                "nuclei": {n: {"pdf": pdf_names[n][0], "reference": pdf_names[n][1]} for n in order},
            },
            sort_keys=False,
        )
    )
    written.append(setup_path)
    log.info("Wrote %s", ", ".join(map(str, written)))


# --------------------------------------------------------------------------- #


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--runcard", required=True, help="n3fit runcard (datasets, theory, cuts)")
    parser.add_argument("--output", default="nuclear_covmat.csv")
    parser.add_argument("--proton-pdf", default=DEFAULT_PROTON_PDF,
                        help="reference proton PDF (central member) for heavy nuclei "
                        f"[default: {DEFAULT_PROTON_PDF}]")
    parser.add_argument("--npdf-family", default=DEFAULT_NPDF_FAMILY,
                        help="nuclear PDF family for heavy nuclei (bound-proton sets) "
                        f"[default: {DEFAULT_NPDF_FAMILY}]")
    parser.add_argument("--deuteron-pdf", default=DEFAULT_DEUTERON_PDF,
                        help=f"self-determined deuteron PDF set [default: {DEFAULT_DEUTERON_PDF}]")
    parser.add_argument("--deuteron-reference", default=DEFAULT_DEUTERON_REFERENCE,
                        help="reference proton PDF for the deuteron "
                        f"[default: {DEFAULT_DEUTERON_REFERENCE}]")
    parser.add_argument("--save-nuisances", action="store_true",
                        help="also write the nuisance vectors beta (S = beta beta^T)")
    parser.add_argument("--datasets", nargs="*", help="restrict to these runcard dataset names")
    parser.add_argument("--target-slot", nargs="*", default=[], metavar="DATASET=1|2")
    parser.add_argument("--max-replicas", type=int, default=None)
    parser.add_argument("--download", action="store_true", help="download missing nNNPDF3.0 sets")
    parser.add_argument("--allow-double-counting", action="store_true")
    parser.add_argument("--isospin-tol", type=float, default=ISOSPIN_TOL,
                        help="max relative change under p<->n allowed for deuteron FK tables")
    parser.add_argument("--skip-checks", action="store_true")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
    build(args)


if __name__ == "__main__":
    main()
