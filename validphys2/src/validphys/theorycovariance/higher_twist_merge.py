"""Merge complete dataset-owned PC error matrices into independent blocks."""

from collections import namedtuple
import logging

from matplotlib.colors import Normalize, SymLogNorm
import numpy as np
import pandas as pd

from reportengine import collect
from reportengine.checks import check
from reportengine.figure import figure
from reportengine.table import table
from validphys import plotutils
from validphys.theorycovariance import higher_twist_posterior as pc
from validphys.theorycovariance.output import matrix_plot_labels

PCMergeFit = namedtuple("PCMergeFit", "name parameters basis posterior shifts datasets pdf")
PCMergedPosterior = namedtuple("PCMergedPosterior", "mean covariance owners")
_DIS_PARAMETERS = ("f2p", "f2d", "dis_cc")
log = logging.getLogger(__name__)


def pc_merge_fit(
    fit,
    pc_parameters,
    pc_parameter_basis,
    pc_combination_posterior,
    pc_shifts,
    pc_datasets,
    pc_covmat_pdf,
):
    """Compact per-fit inputs; retain no full experimental or theory matrices."""
    return PCMergeFit(
        fit.name,
        pc_parameters,
        pc_parameter_basis,
        pc_combination_posterior,
        pc_shifts,
        pc_datasets,
        pc_covmat_pdf,
    )


pc_merge_fit_context = collect("pc_merge_fit", ("pc_fit_context",))


def pc_merge_inputs(fits, pc_merge_api):
    """Resolve one fit at a time, releasing its heavy reportengine graph afterwards.

    Collecting all fits in the outer graph would retain every fit's full
    experimental covariance and prediction intermediates simultaneously.
    """
    check(len(fits) > 0, "Provide at least one fit to merge.")
    check(len({fit.name for fit in fits}) == len(fits), "Merge fits must be distinct.")
    inputs = []
    for fit in fits:
        log.info("Extracting PC merge inputs from %s", fit.name)
        inputs.append(pc_merge_api.pc_merge_fit_context(fit=fit.name)[0])
    return inputs


def _reference(inputs):
    check(len(inputs) > 0, "Provide at least one fit to merge.")
    return inputs[0]


def _dis_basis(item, reference):
    """Align physical DIS nodes, allowing different widths but identical fixed nodes."""
    names = [name for name in _DIS_PARAMETERS if name in reference.parameters]
    check(names, "The DIS comparison needs DIS PC parameters in the first fit.")
    check(
        set(names) == set(_DIS_PARAMETERS).intersection(item.parameters),
        f"DIS parameter types differ between {item.name} and {reference.name}.",
    )
    for name in names:
        par, ref = item.parameters[name], reference.parameters[name]
        check(
            np.array_equal(par["nodes"], ref["nodes"]),
            f"DIS node positions differ for {name} in {item.name}.",
        )
        check(
            np.array_equal(np.asarray(par["yshift"]) == 0, np.asarray(ref["yshift"]) == 0),
            f"Fixed DIS nodes differ for {name} in {item.name}.",
        )
    labels = reference.basis.index[reference.basis.index.get_level_values("HT").isin(names)]
    return item.basis.loc[labels]


def _dis_posterior(item, reference):
    basis = _dis_basis(item, reference)
    return basis, basis @ item.posterior.mean, basis @ item.posterior.covariance @ basis.T


def _owned_indices(inputs, overrides, selected):
    """First occurrence in the input list owns shared datasets."""
    check(len(inputs) > 0, "Provide at least one fit to merge.")
    available = {item.name: set(item.shifts.index.get_level_values("dataset")) for item in inputs}
    owners = {}
    for item in inputs:
        for dataset in item.shifts.index.get_level_values("dataset"):
            owners.setdefault(dataset, item.name)
    check(overrides is None or isinstance(overrides, dict), "pc_dataset_owners must be a mapping.")
    for dataset, owner in (overrides or {}).items():
        check(
            owner in available and dataset in available[owner],
            f"Dataset {dataset} is not available in its requested owner {owner}.",
        )
        owners[dataset] = owner
    if selected is not None:
        check(
            isinstance(selected, list) and len(selected) == len(set(selected)),
            "pc_merge_datasets must be a list of distinct dataset names.",
        )
        check(set(selected) <= owners.keys(), "pc_merge_datasets contains unavailable datasets.")
        owners = {name: owners[name] for name in selected}
    result = []
    for item in inputs:
        index = item.shifts.index
        mask = [owners.get(name) == item.name for name in index.get_level_values("dataset")]
        index = index[mask]
        check(index.droplevel(0).is_unique, f"Duplicate data-point labels in {item.name}.")
        if len(index):
            result.append((item, index))
    check(result, "No owned data points selected for the PC merge.")
    return result


def pc_merged_posterior(pc_merge_inputs, pc_dataset_owners=None, pc_merge_datasets=None):
    """Owned means and block-diagonal Cpost, before forming the effective error blocks.

    Defaults: the first fit owns every shared dataset it contains. Optional
    ownership overrides map dataset names to fit names. pc_merge_datasets
    restricts the output; otherwise the union of fitted datasets is included.
    Only the owner's fitted points are retained, with their original point IDs.
    """
    owned = _owned_indices(pc_merge_inputs, pc_dataset_owners, pc_merge_datasets)
    means, owners, blocks = [], [], []
    for item, index in owned:
        beta = item.shifts.loc[index].to_numpy()
        nodes = pc.pc_posterior(item.posterior, item.basis)
        means.append(pc._prediction_mean(item.datasets, item.pdf, item.parameters, nodes, index))
        owners.append(pd.Series(item.name, index=index, name="owner"))
        blocks.append(beta @ item.posterior.covariance.to_numpy() @ beta.T)
    mean, owner = pd.concat(means), pd.concat(owners)
    covariance = np.zeros((len(mean), len(mean)))
    start = 0
    for block in blocks:
        end = start + len(block)
        covariance[start:end, start:end] += block
        start = end
    covariance = (covariance + covariance.T) / 2
    return PCMergedPosterior(
        mean, pd.DataFrame(covariance, index=mean.index, columns=mean.index), owner
    )


@table
def pc_merged_prediction_covmat(pc_merged_posterior):
    """Export the merged Cpost, without the factor or the mean outer product."""
    return pc_merged_posterior.covariance


@table
def pc_merged_mean_shift(pc_merged_posterior):
    """Owned mean shifts and source fit, aligned with the merged matrix."""
    return pd.concat([pc_merged_posterior.mean, pc_merged_posterior.owners], axis=1)


@table
@pc.check_pc_covariance_factor
def pc_merged_covmat(pc_merged_posterior, pc_covariance_factor=2.0):
    """Export block_diag(factor * Cpost_k + dT_k dT_k.T) over dataset owners.

    Means enter the uncertainty within each owner's block; the theory is not
    shifted. Both centred and mean contributions vanish between different owners.
    """
    mean, covariance, owners = pc_merged_posterior
    result = pd.DataFrame(0.0, index=mean.index, columns=mean.index)
    for owner in owners.unique():
        index = owners.index[owners == owner]
        result.loc[index, index] = pc.pc_shift_covmat(
            covariance.loc[index, index], mean.loc[index], pc_covariance_factor
        )
    return result


def _plot_merged_matrix(matrix, title, norm, colorbar_label):
    """Show nonzero-variance rows in export order, with dataset labels and boundaries."""
    active = np.diag(matrix) > 0
    # An identically zero covariance is valid (e.g. f=0 and zero mean shifts).
    if active.any():
        matrix = matrix.loc[active, active]
    fig, ax = plotutils.subplots(figsize=(15, 13))
    image = ax.matshow(matrix, cmap="Spectral_r", norm=norm)
    fig.colorbar(image, ax=ax, label=colorbar_label)
    ticks, names, boundaries = matrix_plot_labels(matrix.droplevel(0))
    ax.set_xticks(ticks, names, rotation=90, fontsize=7)
    ax.set_yticks(ticks, names, fontsize=7)
    ax.xaxis.tick_bottom()
    for boundary in boundaries[1:-1]:
        ax.axvline(boundary - 0.5, color="grey", linestyle="--", linewidth=0.5)
        ax.axhline(boundary - 0.5, color="grey", linestyle="--", linewidth=0.5)
    ax.set(title=title, xlabel="Dataset", ylabel="Dataset")
    return fig


@figure
def plot_pc_merged_covmat(pc_merged_covmat):
    """Final independent owner blocks in prediction-unit products, on a symmetric log scale."""
    limit = np.abs(pc_merged_covmat.to_numpy()).max() or 1.0
    return _plot_merged_matrix(
        pc_merged_covmat,
        "Merged PC covariance",
        SymLogNorm(linthresh=limit * 1e-6, vmin=-limit, vmax=limit),
        "Covariance [product of prediction units]",
    )


@figure
def plot_pc_merged_corrmat(pc_merged_covmat):
    """Final error correlations, including mean outer products within owners only."""
    return _plot_merged_matrix(
        pc._correlation(pc_merged_covmat),
        "Merged PC correlations",
        Normalize(vmin=-1, vmax=1),
        "Correlation",
    )


@figure
def plot_pc_merged_prediction_covmat(pc_merged_prediction_covmat):
    """Uninflated centred posterior blocks, without mean outer products."""
    limit = np.abs(pc_merged_prediction_covmat.to_numpy()).max() or 1.0
    return _plot_merged_matrix(
        pc_merged_prediction_covmat,
        "Merged centred PC posterior covariance",
        SymLogNorm(linthresh=limit * 1e-6, vmin=-limit, vmax=limit),
        "Covariance [product of prediction units]",
    )


@figure
def plot_pc_merged_prediction_corrmat(pc_merged_prediction_covmat):
    """Correlations of the centred posterior, without mean outer products."""
    return _plot_merged_matrix(
        pc._correlation(pc_merged_prediction_covmat),
        "Merged centred PC posterior correlations",
        Normalize(vmin=-1, vmax=1),
        "Correlation",
    )


@table
def pc_merge_dis_comparison(pc_merge_inputs):
    """Compare the input DIS node means and widths against the first fit.

    Differences in units of combined marginal errors are descriptive, not
    significance tests: all input fits share DIS measurements.
    """
    reference = _reference(pc_merge_inputs)
    _, ref_mean, ref_cov = _dis_posterior(reference, reference)
    ref_std = np.sqrt(np.maximum(0, np.diag(ref_cov)))
    frames = {}
    for item in pc_merge_inputs:
        _, mean, covariance = _dis_posterior(item, reference)
        std = np.sqrt(np.maximum(0, np.diag(covariance)))
        scale = np.sqrt(std**2 + ref_std**2)
        difference = (mean - ref_mean).to_numpy()
        frames[item.name] = pd.DataFrame(
            {
                "mean": mean,
                "std": std,
                "reference_mean": ref_mean,
                "reference_std": ref_std,
                "difference_over_combined_std": np.divide(
                    difference, scale, out=np.zeros_like(difference), where=scale != 0
                ),
            }
        )
    return pd.concat(frames, names=["fit"])


@table
def pc_merge_dis_covmats(pc_merge_inputs):
    """Input DIS covariance matrices, stacked by fit for compatibility checks."""
    reference = _reference(pc_merge_inputs)
    return pd.concat(
        {item.name: _dis_posterior(item, reference)[2] for item in pc_merge_inputs}, names=["fit"]
    )
