"""Dataset ownership and independent effective PC error blocks."""

from types import SimpleNamespace

from matplotlib import pyplot as plt
import numpy as np
from numpy.testing import assert_allclose
import pandas as pd
import pytest
from scipy.linalg import block_diag

from reportengine.checks import CheckError
from reportengine.resourcebuilder import ResourceError
from validphys.api import API
from validphys.theorycovariance import higher_twist_merge as merge
from validphys.theorycovariance import higher_twist_posterior as pc


def _fit(name, dmean, dcov, regression, residual, jmean, factorised=False):
    """Generate a joint Gaussian independently via J = muJ + A(D-muD) + eps."""
    parameters = {"f2p": {"nodes": [0, 0.5, 1], "yshift": [1.0, 1.0, 0.0]}}
    for key in pc._DIJET_FACTORS if factorised else ("Hj",):
        parameters[key] = {"nodes": [0, 1], "yshift": [1.0, 1.0]}
    basis = pc.pc_parameter_basis(parameters)
    nj = len(jmean)
    transform = np.eye(3 + nj)
    transform[3:, :2] = regression
    covariance = transform @ block_diag(dcov, np.ones((1, 1)), residual) @ transform.T
    posterior = pc.PCPosterior(
        pd.Series(np.r_[dmean, 0.0, jmean], index=basis.columns),
        pd.DataFrame(covariance, index=basis.columns, columns=basis.columns),
        pd.DataFrame(np.eye(len(basis.columns)), index=basis.columns, columns=basis.columns),
    )
    # Shared DIS, a private jet sector, and an unaffected dataset. Nonconsecutive IDs.
    index = pd.MultiIndex.from_tuples(
        [
            ("DIS NC", "DIS", 2),
            ("DIS NC", "DIS", 7),
            ("JETS", name, 5),
            ("JETS", name, 9),
            ("DY", "unchanged", 3),
        ],
        names=["group", "dataset", "id"],
    )
    beta = np.zeros((5, len(basis.columns)))
    beta[:2, :2] = [[1, 0.2], [0.3, 1.1]]
    beta[2:4, 3:] = np.arange(1, 2 * nj + 1).reshape(2, nj) / 5
    # Node response used only for a simple physical mean in the merge tests.
    node_response = np.zeros((5, len(basis)))
    node_response[:2, :2] = beta[:2, :2]
    node_response[2:4, 3:] = 0.5
    return merge.PCMergeFit(
        name,
        parameters,
        basis,
        posterior,
        pd.DataFrame(beta, index=index, columns=basis.columns),
        node_response,
        None,
    )


@pytest.fixture
def inputs(monkeypatch):
    items = [
        _fit(
            "reference",
            [1, -1],
            [[2, 0.4], [0.4, 1]],
            [[0.2, -0.3], [0.4, 0.6]],
            [[1, 0.2], [0.2, 2]],
            [2, 3],
        ),
        _fit(
            "sector2",
            [-1, 2],
            [[1, -0.1], [-0.1, 3]],
            [[-0.5, 0.1], [0.2, 0.7]],
            [[2, -0.3], [-0.3, 1]],
            [-2, 1],
        ),
        _fit(
            "sector3",
            [0.5, 0.2],
            [[3, 0.2], [0.2, 2]],
            [[0.3, 0.2], [-0.1, 0.4]],
            [[1, 0.1], [0.1, 1]],
            [1, -3],
        ),
    ]

    def mean_shift(datasets, pdf, parameters, posterior, index):
        full_index = next(item.shifts.index for item in items if item.datasets is datasets)
        return pd.Series(datasets @ posterior.mean, index=full_index, name="mean_shift").loc[index]

    monkeypatch.setattr(pc, "_prediction_mean", mean_shift)
    return items


@pytest.mark.parametrize("factor", [0, 1, 2, 3.5])
def test_independent_merge_preserves_owned_blocks(inputs, factor):
    result = API.pc_merged_posterior(pc_merge_inputs=inputs)
    indices = [inputs[0].shifts.index, inputs[1].shifts.index[2:4], inputs[2].shifts.index[2:4]]
    expected_cov, expected_mean = [], []
    for item, index in zip(inputs, indices):
        expected_cov.append(pc.pc_prediction_covmat(item.posterior, item.shifts).loc[index, index])
        expected_mean.append(
            pd.Series(
                item.datasets @ pc.pc_posterior(item.posterior, item.basis).mean,
                index=item.shifts.index,
            ).loc[index]
        )
    mean = np.concatenate(expected_mean)
    covariance = block_diag(*expected_cov)
    assert_allclose(result.mean, mean)
    assert_allclose(result.covariance, covariance)
    output = API.pc_merged_covmat(pc_merged_posterior=result, pc_covariance_factor=factor)
    effective_blocks = [
        factor * cov + np.outer(mu, mu) for cov, mu in zip(expected_cov, expected_mean)
    ]
    assert_allclose(output, block_diag(*effective_blocks))
    assert np.count_nonzero(output.iloc[:5, 5:]) == 0
    assert np.count_nonzero(output.iloc[5:7, 7:]) == 0
    # Shared DIS appears once, and its same-owner DIS--jet entries survive.
    assert np.any(output.iloc[:2, 2:4].to_numpy() != 0)
    assert_allclose(np.diag(output), factor * np.diag(covariance) + mean**2)
    assert output.index.equals(result.mean.index)
    assert output.columns.equals(result.mean.index)
    assert list(result.owners) == ["reference"] * 5 + ["sector2"] * 2 + ["sector3"] * 2
    assert result.mean.index.droplevel(0).is_unique
    assert np.linalg.eigvalsh(output).min() > -1e-10
    # Forming the effective error must not change the saved posterior or its mean.
    assert_allclose(result.mean, mean)
    assert_allclose(result.covariance, covariance)


def test_covariance_factor_scales_only_centred_blocks(inputs):
    posterior = merge.pc_merged_posterior(inputs)
    one = merge.pc_merged_covmat(posterior, pc_covariance_factor=1)
    two = merge.pc_merged_covmat(posterior, pc_covariance_factor=2)
    assert_allclose(two - one, posterior.covariance)


def test_factorised_merge_keeps_full_combination_covariance(inputs):
    item = _fit(
        "dijets",
        [1, 2],
        [[2, 0.1], [0.1, 1]],
        [[0.1, 0.2], [0.2, -0.3], [0.3, 0.4], [-0.4, 0.2]],
        np.eye(4),
        [1, 2, -1, 0],
        factorised=True,
    )
    inputs.append(item)
    posterior = merge.pc_merged_posterior(inputs)
    matrix = merge.pc_merged_covmat(posterior, pc_covariance_factor=1)
    assert np.linalg.matrix_rank(item.basis) < item.basis.shape[1]
    index = item.shifts.index[2:4]
    beta = item.shifts.loc[index].to_numpy()
    nodes = pc.pc_posterior(item.posterior, item.basis)
    mean = (item.datasets @ nodes.mean)[2:4]
    expected = beta @ item.posterior.covariance.to_numpy() @ beta.T + np.outer(mean, mean)
    assert_allclose(matrix.loc[index, index], expected)
    assert np.count_nonzero(matrix.loc[index, inputs[0].shifts.index]) == 0


def test_effective_blocks_follow_owner_labels_after_reordering(inputs):
    posterior = merge.pc_merged_posterior(inputs)
    expected = merge.pc_merged_covmat(posterior)
    order = [5, 0, 7, 1, 8, 2, 6, 3, 4]
    reordered = posterior._replace(
        mean=posterior.mean.iloc[order],
        covariance=posterior.covariance.iloc[order, order],
        owners=posterior.owners.iloc[order],
    )
    pd.testing.assert_frame_equal(merge.pc_merged_covmat(reordered), expected.iloc[order, order])


def test_ownership_fit_order_and_subset(inputs):
    result = merge.pc_merged_posterior(
        [inputs[1], inputs[0], inputs[2]], pc_merge_datasets=["DIS", "sector3"]
    )
    assert list(result.owners) == ["sector2", "sector2", "sector3", "sector3"]
    assert list(result.mean.index.get_level_values("id")) == [2, 7, 5, 9]
    result = merge.pc_merged_posterior(
        inputs, pc_dataset_owners={"DIS": "sector3"}, pc_merge_datasets=["DIS"]
    )
    assert set(result.owners) == {"sector3"}
    for kwargs, match in (
        ({"pc_dataset_owners": {"DIS": "missing"}}, "not available"),
        ({"pc_merge_datasets": ["unknown"]}, "unavailable"),
        ({"pc_merge_datasets": []}, "No owned"),
    ):
        with pytest.raises(CheckError, match=match):
            merge.pc_merged_posterior(inputs, **kwargs)


def test_dis_alignment_and_fixed_nodes(inputs):
    reference, item = inputs[:2]
    reordered = item._replace(basis=item.basis.iloc[::-1])
    _, expected_mean, expected_cov = merge._dis_posterior(item, reference)
    _, actual_mean, actual_cov = merge._dis_posterior(reordered, reference)
    assert_allclose(actual_mean, expected_mean)
    assert_allclose(actual_cov, expected_cov)
    for par, match in (
        ({"nodes": [0, 0.4, 1], "yshift": [1, 1, 0]}, "positions differ"),
        ({"nodes": [0, 0.5, 1], "yshift": [1, 1, 1]}, "Fixed DIS nodes differ"),
    ):
        changed = item._replace(parameters={**item.parameters, "f2p": par})
        with pytest.raises(CheckError, match=match):
            merge._dis_posterior(changed, reference)
    comparison = merge.pc_merge_dis_comparison(inputs)
    assert_allclose(comparison.loc["reference", "difference_over_combined_std"], 0)
    assert_allclose(comparison.loc[("sector2", "f2p", "f2p(2)"), "std"], 0)
    matrices = merge.pc_merge_dis_covmats(inputs)
    assert_allclose(
        matrices.loc["reference"],
        reference.posterior.covariance.iloc[:3, :3] * np.outer([1, 1, 0], [1, 1, 0]),
    )


@pytest.mark.parametrize("factor", [-1, np.inf, np.nan, "two", True])
def test_invalid_factor_is_rejected_before_execution(factor):
    with pytest.raises(ResourceError, match="non-negative"):
        API.pc_merged_covmat(pc_merged_posterior=None, pc_covariance_factor=factor)


def test_empty_merge_is_rejected():
    with pytest.raises(CheckError, match="at least one fit"):
        merge.pc_merged_posterior([])


def test_nested_fit_resolution_preserves_environment():
    # In particular, a CLI --no-net loader must not become a default network loader.
    assert API.pc_merge_api().loadedenv is API.loadedenv


@pytest.mark.parametrize("centred", [False, True])
def test_merged_heatmaps_show_dataset_labels_in_export_order(inputs, centred):
    posterior = merge.pc_merged_posterior(inputs)
    resource = "pc_merged_prediction_covmat" if centred else "pc_merged_covmat"
    matrix = getattr(API, resource)(pc_merged_posterior=posterior, pc_covariance_factor=3)
    if centred:
        assert_allclose(matrix, posterior.covariance)
    active = np.diag(matrix) > 0
    expected = matrix.loc[active, active]
    covfig = getattr(API, f"plot_{resource}")(**{resource: matrix})
    corrfig = getattr(API, f"plot_{resource.replace('covmat', 'corrmat')}")(**{resource: matrix})
    try:
        assert_allclose(covfig.axes[0].images[0].get_array(), expected)
        assert_allclose(
            corrfig.axes[0].images[0].get_array(),
            expected / np.sqrt(np.outer(np.diag(expected), np.diag(expected))),
        )
        assert [label.get_text() for label in covfig.axes[0].get_xticklabels()] == [
            "DIS",
            "reference",
            "sector2",
            "sector3",
        ]
    finally:
        plt.close(covfig)
        plt.close(corrfig)
    # A valid zero error model must still render, rather than fail on empty axes/log bounds.
    zero = matrix * 0
    fig = getattr(API, f"plot_{resource}")(**{resource: zero})
    try:
        fig.canvas.draw()
        assert_allclose(fig.axes[0].images[0].get_array(), zero)
    finally:
        plt.close(fig)


def test_prediction_mean_product_and_ratio_conventions(monkeypatch):
    parameters = {key: {"nodes": [0, 1], "yshift": [1, 1]} for key in pc._DIJET_FACTORS}
    basis = pc.pc_parameter_basis(parameters)
    posterior = pc.PCPosterior(
        pd.Series([1, 2, 3, 4], index=basis.index),
        pd.DataFrame(np.eye(4) + 0.2, index=basis.index, columns=basis.index),
        basis @ basis.T,
    )
    index = pd.MultiIndex.from_tuples(
        [("DIJET", "jets", 3), ("OTHER", "zero", 0)], names=["group", "dataset", "id"]
    )

    def response(ds, pdf, pars, combinations=pc.construct_pars_combs):
        return {
            c["label"]: np.array(
                [c["comb"][pc._DIJET_FACTORS[0]][0] * c["comb"][pc._DIJET_FACTORS[1]][1]]
            )
            for c in combinations(pars, pc._DIJET_FACTORS)
        }

    monkeypatch.setattr(pc, "compute_deltas_pc", response)
    result = pc.pc_prediction_mean(
        [SimpleNamespace(name="jets")], None, parameters, posterior, index
    )
    assert_allclose(result, [1 * 4 + 0.2, 0])
    # For a ratio, the existing convention is evaluation at means, not B @ mean.
    monkeypatch.setattr(
        pc,
        "compute_deltas_pc",
        lambda ds, pdf, pars, comb: {
            "all": np.array([(1 + pars["f2d"]["yshift"][0]) / (1 + pars["f2p"]["yshift"][0]) - 1])
        },
    )
    parameters = {key: {"nodes": [0, 1], "yshift": [1, 1]} for key in ("f2p", "f2d")}
    basis = pc.pc_parameter_basis(parameters)
    posterior = posterior._replace(mean=pd.Series([1, 2, 3, 4], index=basis.index))
    result = pc.pc_prediction_mean(
        [SimpleNamespace(name="jets")], None, parameters, posterior, index
    )
    assert_allclose(result, [1, 0])
