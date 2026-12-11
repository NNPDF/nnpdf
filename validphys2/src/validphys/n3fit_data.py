"""
n3fit_data.py

Providers which prepare the data ready for
:py:func:`n3fit.performfit.performfit`.
"""

from collections import abc, defaultdict
from copy import copy
import functools
import hashlib
import logging

import numpy as np
import pandas as pd

from reportengine import collect, namespaces
from reportengine.table import table
from validphys.core import IntegrabilitySetSpec, TupleComp
from validphys.n3fit_data_utils import validphys_group_extractor

log = logging.getLogger(__name__)


class Hashrray(TupleComp):
    """Wrapper class to hash a numpy array so it can be cached."""

    def __init__(self, array):
        self.array = array
        super().__init__(hash(self.array.tobytes()))


def _per_replica(f):
    """Decorator to be used on top of reportengine's decorators.
    It replaces the preparation step of the decorator with a custom function,
    which modifies the output behaviour when there is a collection of replicas.

    If there is no ``replica_path`` in the environment or collection over replicas
    this function does nothing. Otherwise, it removes the replica number from the
    output file and directs the output to ``replica_<replica>`` instead.
    """
    original_prepare = f.prepare

    def prepare_replica_path(*, spec, namespace, environment, **kwargs):
        if not hasattr(environment, "replica_path") or "replicas" not in namespace:
            return original_prepare(spec=spec, namespace=namespace, environment=environment)

        if not isinstance(namespace["replicas"], abc.Collection):
            return original_prepare(spec=spec, namespace=namespace, environment=environment)

        # Loop over the function input arguments to find the collection of replicas
        # pass down all other arguments unchanged
        rnumber = None
        new_nsspec = []
        for farg in spec.nsspec:
            if isinstance(farg, abc.Collection) and farg[0] == "replicas":
                rnumber = namespaces.value_from_spcec_ele(namespace, farg)
            else:
                new_nsspec.append(farg)
        if rnumber is None:
            raise ValueError("Wrong call to @_replica_table, no replica number found.")

        replica_path = environment.replica_path / f"replica_{rnumber}"

        new_env = copy(environment)
        new_env.table_folder = replica_path
        new_spec = spec._replace(nsspec=tuple(new_nsspec))

        return original_prepare(spec=new_spec, namespace=namespace, environment=new_env)

    f.prepare = prepare_replica_path

    return f


def replica_trvlseed(replica, trvlseed, same_trvl_per_replica=False):
    """Generates the ``trvlseed`` for a ``replica``."""
    # TODO: move to the new infrastructure
    # https://numpy.org/doc/stable/reference/random/index.html#introduction
    np.random.seed(seed=trvlseed)
    if same_trvl_per_replica:
        return np.random.randint(0, pow(2, 31))
    for _ in range(replica):
        res = np.random.randint(0, pow(2, 31))
    return res


def replica_nnseed(replica, nnseed):
    """Generates the ``nnseed`` for a ``replica``."""
    np.random.seed(seed=nnseed)
    for _ in range(replica):
        res = np.random.randint(0, pow(2, 31))
    return res


def replica_mcseed(replica, mcseed, genrep):
    """Generates the ``mcseed`` for a ``replica``."""
    if not genrep:
        return None
    np.random.seed(seed=mcseed)
    for _ in range(replica):
        res = np.random.randint(0, pow(2, 31))
    return res


def replica_luxseed(replica, luxseed):
    """Generate the ``luxseed`` for a ``replica``.
    Identical to replica_nnseed but used for a different purpose.
    """
    return replica_nnseed(replica, luxseed)


def group_replica_mcseed(replica_mcseed, groups_dataset_inputs_loaded_cd_with_cuts, genrep=True):
    """Generates the ``mcseed`` for a group of datasets. This is done by hashing the names
    of the datasets in the group and adding it to the ``replica_mcseed``

    Parameters
    ----------
    groups_dataset_inputs_loaded_cd_with_cuts : list[:py:class:`nnpdf_data.coredata.CommonData`]
        List of CommonData objects which stores information about systematic errors,
        their treatment and description, for each dataset.
    replica_mcseed : int
    """
    if not genrep:
        return None
    names_for_salt = []
    # Try to use the new dataset name, but make older runs reproducible by keeping the old names.
    # WARNING: don't rely on this behaviour, this might be removed in future releases

    for loaded_cd in groups_dataset_inputs_loaded_cd_with_cuts:
        if loaded_cd.legacy_names is None:
            names_for_salt.append(loaded_cd.setname)
        else:
            names_for_salt.append(loaded_cd.legacy_names[0])
    name_salt = "-".join(names_for_salt)

    name_seed = int(hashlib.sha256(name_salt.encode()).hexdigest(), 16) % 10**8
    res = name_seed + replica_mcseed
    return res


class _Masks(TupleComp):
    """Class holding the training validation mask for a group of datasets
    If the same group of dataset receives the same trvlseed then the mask
    will be the same.
    This class holds said information so it can be reused easily, i.e.,
    ``group_name`` and ``seed`` define the ``masks``.

    In case of the diagonal basis, the ``rotation`` is a tuple of the eigenvalues and
    eigenvectors of the fitting covariance matrix.
    """

    def __init__(self, group_name, seed, tr_masks, vl_masks):
        """
        Initialize the _Masks object.

        Parameters
        ----------
        group_name : str
            The name of the group of datasets.
        seed : int
            The seed used for generating the masks.
        tr_masks : list[np.array]
            List of boolean arrays representing the training masks.
        vl_masks : list[np.array]
            List of boolean arrays representing the validation masks.
        """

        self.tr_masks = tr_masks
        self.vl_masks = vl_masks

        super().__init__(group_name, seed)


def diagonal_masks(data, replica_trvlseed, diagonal_frac=0.75):

    nameseed = int(hashlib.sha256(str(data).encode()).hexdigest(), 16) % 10**8
    nameseed += replica_trvlseed
    rng = np.random.Generator(np.random.PCG64(nameseed))
    # Only the number of points (=eigenvalues) is needed. Depending on the t0
    # covmat, using `dataset_inputs_covmat_t0_considered`, made reportengine
    # rebuild full covmats in every replica's namespace.
    ndata = sum(cd.ndata for cd in data.load_commondata())

    # construct training mask by selecting a fraction of the eigenvalues
    trmax = int(ndata * diagonal_frac)
    tr_mask = np.concatenate([np.ones(trmax, dtype=bool), np.zeros(ndata - trmax, dtype=bool)])
    rng.shuffle(tr_mask)
    vl_mask = ~tr_mask

    # alternative implementation, but n_tr is not the same for all replicas this way
    # tr_mask = np.random.random(ndata) < diagonal_frac

    return _Masks(str(data), replica_trvlseed, [tr_mask], [vl_mask])


def standard_masks(data, replica_trvlseed):
    """Generate the boolean masks used to split data into training and
    validation points. Returns a list of 1-D boolean arrays, one for each
    dataset. Each array has length equal to N_data, the datapoints which
    will be included in the training are ``True`` such that

        tr_data = data[tr_mask]

    """
    nameseed = int(hashlib.sha256(str(data).encode()).hexdigest(), 16) % 10**8
    nameseed += replica_trvlseed
    # TODO: update this to new random infrastructure.
    rng = np.random.Generator(np.random.PCG64(nameseed))

    trmask_partial = []
    vlmask_partial = []
    nomasking = True
    for dataset in data.datasets:
        # TODO: python commondata will not require this rubbish.
        # all data if cuts are None
        cuts = dataset.cuts
        ndata = len(cuts.load()) if cuts else dataset.commondata.ndata
        if ndata == 0:
            tr_mask = []
            vl_mask = []
            continue

        frac = dataset.frac
        # nomasking turns to False as soon as one frac is not equal to 1
        nomasking &= frac == 1.0
        # We do this so that a given dataset will always have the same number of points masked
        trmax = int(ndata * frac)
        if trmax == 0:
            # If that number is 0, then get 1 point with probability frac
            trmax = int(rng.random() < frac)
        tr_mask = np.concatenate([np.ones(trmax, dtype=bool), np.zeros(ndata - trmax, dtype=bool)])
        rng.shuffle(tr_mask)
        vl_mask = ~tr_mask
        trmask_partial.append(tr_mask)
        vlmask_partial.append(vl_mask)
    # if we are not masking, remove the seed from the object
    if nomasking:
        replica_trvlseed = None
    return _Masks(str(data), replica_trvlseed, trmask_partial, vlmask_partial)


def kfold_masks(kpartitions, data):
    """Collect the masks (if any) due to kfolding for this data.
    These will be applied to the experimental data before starting
    the training of each fold.

    Parameters
    ----------
    kpartitions: list[dict]
        list of partitions, each partition dictionary with key-value pair
        `datasets` and a list containing the names of all datasets in that
        partition. See n3fit/runcards/Basic_hyperopt.yml for an example
        runcard or the hyperopt documentation for an expanded discussion on
        k-fold partitions.
    data: validphys.core.DataGroupSpec
        full list of data which is to be partitioned.

    Returns
    -------
    kfold_masks: list[np.array]
        A list containing a boolean array for each partition. Each array is
        a 1-D boolean array with length equal to the number of cut datapoints
        in ``data``. If a dataset is included in a particular fold then the
        mask will be True for the elements corresponding to those datasets
        such that data.load().get_cv()[kfold_masks[i]] will return the
        datapoints in the ith partition. See example below.

    Examples
    --------
    >>> from validphys.api import API
    >>> partitions = [
    ... {"datasets": [
    ...    "HERA_CC_318GEV_EM-SIGMARED",
    ...    "HERA_NC_225GEV_EP-SIGMARED",
    ...    "NMC_NC_NOTFIXED_P_EM-SIGMARED",
    ...    "NUTEV_CC_NOTFIXED_FE_NB-SIGMARED",
    ... ]},
    ... {"datasets": [
    ...    "HERA_CC_318GEV_EP-SIGMARED",
    ...    "HERA_NC_251GEV_EP-SIGMARED",
    ...    "NMC_NC_NOTFIXED_EM-F2",
    ...    "NUTEV_CC_NOTFIXED_FE_NU-SIGMARED",
    ... ]},
    ... ]
    >>> ds_inputs = [
    ...    {"dataset": "HERA_CC_318GEV_EM-SIGMARED", "variant": "legacy"},
    ...    {"dataset": "HERA_NC_225GEV_EP-SIGMARED", "variant": "legacy"},
    ...    {"dataset": "NMC_NC_NOTFIXED_P_EM-SIGMARED", "variant": "legacy"},
    ...    {"dataset": "NUTEV_CC_NOTFIXED_FE_NB-SIGMARED", "variant": "legacy_dw"},
    ...    {"dataset": "HERA_CC_318GEV_EP-SIGMARED", "variant": "legacy"},
    ...    {"dataset": "HERA_NC_251GEV_EP-SIGMARED", "variant": "legacy"},
    ...    {"dataset": "NMC_NC_NOTFIXED_EM-F2", "variant": "legacy"},
    ...    {"dataset": "NUTEV_CC_NOTFIXED_FE_NU-SIGMARED", "variant": "legacy_dw"},]
    >>> kfold_masks = API.kfold_masks(dataset_inputs=ds_inputs, kpartitions=partitions, theoryid=40000000, use_cuts="nocuts")
    >>> len(kfold_masks) # one element for each partition
    2
    >>> kfold_masks[0].shape # mask which splits data into first partition
    (1192,)
    >>> kfold_masks[0].dtype
    dtype('bool')
    >>> data = API.data(dataset_inputs=ds_inputs, theoryid=40000000, use_cuts="nocuts")
    >>> import numpy as np
    >>> central_values = np.concatenate([cd.get_cv() for cd in data.load_commondata()])
    >>> fold_data = central_values[kfold_masks[0]]
    >>> len(fold_data)
    604
    >>> int(kfold_masks[0].sum())
    604

    """
    list_folds = []
    if kpartitions is not None:
        for partition in kpartitions:
            data_fold = partition.get("datasets", [])
            mask = []
            for dataset in data.datasets:
                # TODO: python commondata will not require this rubbish.
                # all data if cuts are None
                cuts = dataset.cuts
                ndata = len(cuts.load()) if cuts else dataset.commondata.ndata
                # If the dataset is in the fold, its mask is full of 0s
                if str(dataset) in data_fold:
                    mask.append(np.zeros(ndata, dtype=bool))
                # otherwise of ones
                else:
                    mask.append(np.ones(ndata, dtype=bool))
            list_folds.append(np.concatenate(mask))
    return list_folds


@functools.lru_cache
def fittable_datasets_masked(data):
    """Generate a list of :py:class:`validphys.n3fit_data_utils.FittableDataSet`
    from a group of dataset and the corresponding training/validation masks
    """
    # This is separated from fitting_data_dict so that we can cache the result
    # when the trvlseed is the same for all replicas (great for parallel replicas)
    return validphys_group_extractor(data.datasets)


def _hashed_dataset_inputs_fitting_covmat(dataset_inputs_fitting_covmat) -> Hashrray:
    """Wrap the covmat into a Hashrray for caches to work"""
    return Hashrray(dataset_inputs_fitting_covmat)


@functools.lru_cache
def _inv_covmat_prepared(
    _hashed_dataset_inputs_fitting_covmat,
    fitting_covmat_name,
    output_path,
    use_thcovmat_in_fitting=False,
    diagonal_basis=True,
):
    """Prepare the covariance matrix and its inverse, optionally transforming to diagonal basis.

    Parameters
    ----------
    _hashed_dataset_inputs_fitting_covmat : Hashrray
        Wrapped covariance matrix for caching purposes.
    output_path : Path
        Path to output directory containing diagonal basis data if needed.
    diagonal_basis : bool, optional
        If True, load pre-computed diagonal basis from tables. If False, use the
        covariance matrix directly and compute the inverse via correlation matrix
        inversion. Default is True.

    Returns
    -------
    covmat : np.ndarray
        The covariance matrix. If diagonal_basis=True it is diagonal and only its
        diagonal (1-D) is returned, otherwise the full matrix.
    inv_total : np.ndarray
        The inverse of the covariance matrix (also only its diagonal if diagonal_basis=True).
    diag_rot : np.ndarray or None
        The rotation matrix (eigenvectors transposed) for diagonal basis transformation.
        Only returned when diagonal_basis=True, otherwise None.
    eig_vals : np.ndarray or None
        The eigenvalues of the correlation matrix. Only returned when
        diagonal_basis=True, otherwise None.
    """
    log.info(
        f"_inv_covmat_prepared called with covmat hash={hash(_hashed_dataset_inputs_fitting_covmat)}"
    )

    diag_rot = None
    eig_vals = None

    if diagonal_basis:
        eigensystem = pd.read_csv(
            fitting_covmat_name, index_col=[0], header=[0], sep="\t|,", engine="python"
        )
        diag_rot = eigensystem.iloc[:, 1:].values
        eig_vals = eigensystem["eig_val"].values
        # Both matrices are diagonal: keep only the diagonals.
        covmat = eig_vals
        inv_total = 1 / eig_vals
    else:
        covmat = _hashed_dataset_inputs_fitting_covmat.array
        diag_inv_sqrt_total = 1 / np.sqrt(np.diag(covmat))
        cormat_total = np.einsum("i, ij, j -> ij", diag_inv_sqrt_total, covmat, diag_inv_sqrt_total)
        inv_total = (
            np.diag(diag_inv_sqrt_total)
            @ np.linalg.inv(cormat_total)
            @ np.diag(diag_inv_sqrt_total)
        )

    return covmat, inv_total, diag_rot, eig_vals


def setupfit_fitting_covmat(dataset_inputs_fitting_covmat, diagonal_basis=True):
    """Prepare the fitting covariance matrix in setupfit and store it for later use
    in the fit. Theory contributions and diagonal basis transformation are specified
    in the input configuration.

    Parameters
    ----------
    dataset_inputs_fitting_covmat : np.ndarray
        The experimental covariance matrix from the datasets.
    diagonal_basis : bool, optional
        If True, transform the covariance matrix to diagonal basis by extracting
        eigenvalues and eigenvectors of the correlation matrix. Default is True.

    Returns
    -------
    covmat : np.ndarray
        The prepared covariance matrix (sum of experimental and theory covmats).
    diagonal_rotation : np.ndarray or None
        The rotation matrix (transposed eigenvectors) to transform data to diagonal basis.
        Only returned if diagonal_basis=True, otherwise None.
    eig_vals : np.ndarray or None
        The eigenvalues of the correlation matrix in diagonal basis.
        Only returned if diagonal_basis=True, otherwise None.
    """
    covmat = dataset_inputs_fitting_covmat
    diagonal_rotation = None
    eig_vals = None

    if diagonal_basis:
        log.info("working in diagonal basis.")

        # convert covmat to correlation
        sigma = np.sqrt(np.diag(covmat))
        sigma_inv = 1 / sigma
        cormat = np.einsum("i, ij, j -> ij", sigma_inv, covmat, sigma_inv)

        # diagonalise the correlation matrix
        eig_vals, v = np.linalg.eigh(cormat)  # cormat = V @ diag(eig_vals) @ V.T
        u = np.einsum("i, ij -> ij", sigma, v)
        rec_covmat = u @ np.diag(eig_vals) @ u.T
        np.testing.assert_allclose(
            covmat,
            rec_covmat,
            rtol=1e-4,
            atol=1e-5,
            err_msg="Diagonalisation failed to reproduce original covmat",
        )

        diagonal_rotation = np.einsum("ij, j -> ij", v.T, sigma_inv)

    return covmat, diagonal_rotation, eig_vals


def fitting_data_dict(
    data,
    make_replica,
    dataset_inputs_loaded_cd_with_cuts,
    masks,
    _inv_covmat_prepared,
    kfold_masks,
    fittable_datasets_masked,
    threshold=0.0,
):
    """
    Provider which takes  the information from validphys ``data``.

    Returns
    -------
    all_dict_out: dict
        Containing all the information of the experiment/dataset
        for training, validation and experimental With the following keys:

        'datasets'
            list of dictionaries for each of the datasets contained in ``data``
        'name'
            name of the ``data`` - typically experiment/group name
        'expdata_true'
            non-replica data
        'covmat'
            full covmat (only its diagonal, 1-D, in the diagonal basis)
        'invcovmat_true'
            inverse of the covmat (non-replica, only its diagonal in the diagonal basis)
        'trmask'
            mask for the training data
        'invcovmat'
            inverse of the covmat for the training data (only its diagonal, 1-D, in the
            diagonal basis)
        'ndata'
            number of datapoints for the training data
        'expdata'
            experimental data (replica'd) for training
        'vlmask'
            (same as above for validation)
        'invcovmat_vl'
            (same as above for validation)
        'ndata_vl'
            (same as above for validation)
        'expdata_vl'
            (same as above for validation)
        'positivity'
            bool - is this a positivity set?
        'count_chi2'
            should this be counted towards the chi2
    """

    # TODO: Plug in the python data loading when available. Including but not
    # limited to: central values, ndata, replica generation, covmat construction
    expdata_true = np.concatenate([d.central_values for d in dataset_inputs_loaded_cd_with_cuts])
    expdata = make_replica
    fittable_datasets = fittable_datasets_masked

    # load covmat stored at the time of vp-setupfit
    covmat, inv_true, diag_rot, eig_vals = _inv_covmat_prepared

    # get the masks - different for each replica so fine to call here
    tr_mask, vl_mask = masks.tr_masks[0], masks.vl_masks[0]
    ndata_tr = np.sum(tr_mask)
    ndata_vl = np.sum(vl_mask)
    if diag_rot is not None:
        # discard the eigenvalues below the set threshold
        tr_mask[eig_vals < threshold] = False
        vl_mask[eig_vals < threshold] = False
        # The inverse covmat is diagonal in this basis: keep only its diagonal.
        inv_diagonal = 1.0 / eig_vals
        invcovmat_tr = inv_diagonal[tr_mask]
        invcovmat_vl = inv_diagonal[vl_mask]
    else:
        # In the fittable datasets the fktables masked for 1-point datasets will be set to 0
        # Here we want to have the data both in training and validation,
        # but set to 0 the data, so that it doesn't affect the chi2 value.

        zero_tr = []
        zero_vl = []
        idx = 0
        for data_mask in masks.tr_masks:
            dlen = len(data_mask)
            if dlen == 1:
                if data_mask[0]:
                    zero_vl.append(idx)
                else:
                    zero_tr.append(idx)
            idx += dlen

        tr_mask = np.concatenate(masks.tr_masks)
        vl_mask = ~tr_mask

        # Now set to true the masks
        tr_mask[zero_tr] = True
        vl_mask[zero_vl] = True
        # And prepare the index to 0 the (inverse) covmat
        data_zero_tr = np.cumsum(tr_mask)[zero_tr] - 1
        data_zero_vl = np.cumsum(vl_mask)[zero_vl] - 1

        covmat_tr = covmat[tr_mask].T[tr_mask]
        covmat_vl = covmat[vl_mask].T[vl_mask]

        # Remove possible correlations for 1-point datasets that should've been masked out
        covmat_tr[data_zero_tr, :] = covmat_tr[:, data_zero_tr] = 0.0
        covmat_vl[data_zero_vl, :] = covmat_vl[:, data_zero_vl] = 0.0
        # Set the diagonal to 1 to avoid infinities or inconsistencies when computing the inverse
        covmat_tr[data_zero_tr, data_zero_tr] = 1.0
        covmat_vl[data_zero_vl, data_zero_vl] = 1.0

        diag_inv_sqrt_covmat_tr = 1 / np.sqrt(np.diag(covmat_tr))
        diag_inv_sqrt_covmat_vl = 1 / np.sqrt(np.diag(covmat_vl))
        cormat_tr = np.einsum(
            "i, ij, j -> ij", diag_inv_sqrt_covmat_tr, covmat_tr, diag_inv_sqrt_covmat_tr
        )
        cormat_vl = np.einsum(
            "i, ij, j -> ij", diag_inv_sqrt_covmat_vl, covmat_vl, diag_inv_sqrt_covmat_vl
        )
        invcovmat_tr = np.einsum(
            "i, ij, j -> ij",
            diag_inv_sqrt_covmat_tr,
            np.linalg.inv(cormat_tr),
            diag_inv_sqrt_covmat_tr,
        )
        invcovmat_vl = np.einsum(
            "i, ij, j -> ij",
            diag_inv_sqrt_covmat_vl,
            np.linalg.inv(cormat_vl),
            diag_inv_sqrt_covmat_vl,
        )

        # Set to 0 the points in the diagonal that were left as 1
        invcovmat_tr[np.ix_(data_zero_tr, data_zero_tr)] = 0.0
        invcovmat_vl[np.ix_(data_zero_vl, data_zero_vl)] = 0.0

        ndata_tr = np.count_nonzero(tr_mask)
        ndata_vl = np.count_nonzero(vl_mask)

        # And subtract them for ndata
        ndata_tr -= len(data_zero_tr)
        ndata_vl -= len(data_zero_vl)

    if diag_rot is not None:
        expdata = diag_rot @ expdata
        expdata_true = diag_rot @ expdata_true

    expdata_tr = expdata[tr_mask].reshape(1, -1)
    expdata_vl = expdata[vl_mask].reshape(1, -1)

    # Now save a dictionary of training/validation/experimental folds
    # for training and validation we need to apply the tr/vl masks
    # for experimental we need to negate the mask
    folds = defaultdict(list)
    for fold in kfold_masks:
        folds["training"].append(fold[tr_mask])
        folds["validation"].append(fold[vl_mask])
        folds["experimental"].append(~fold)

    # This dictionary contains a list of fittable datasets
    # which contains the instructions on how to generate each observable for the fit
    # plus the information that glue all of them together (covmat, ndata, etc)
    # TODO: for consistency with the rest of validphys a FittableGroup should be created

    dict_out = {
        "datasets": fittable_datasets,
        "name": str(data),
        "expdata_true": expdata_true.reshape(1, -1),
        "invcovmat_true": inv_true,
        "covmat": covmat,
        "trmask": tr_mask,
        "invcovmat": invcovmat_tr,
        "ndata": ndata_tr,
        "expdata": expdata_tr,
        "vlmask": vl_mask,
        "invcovmat_vl": invcovmat_vl,
        "ndata_vl": ndata_vl,
        "expdata_vl": expdata_vl,
        "positivity": False,
        "count_chi2": True,
        "folds": folds,
        "data_transformation": diag_rot,
    }
    return dict_out


exps_fitting_data_dict = collect("fitting_data_dict", ("group_dataset_inputs_by_metadata",))


@table
def fitting_covmat_table(output_path, setupfit_fitting_covmat, data_index, diagonal_basis=True):
    """
    Stores the fitting covariance matrix if diagonal_basis is False, else store the rotation matrix and eigenvalues
    """
    covmat, diagonal_rotation, eig_vals = setupfit_fitting_covmat

    if not diagonal_basis:
        log.info("Saving fitting covmat")
        if not hasattr(covmat, "index"):
            return pd.DataFrame(covmat, index=data_index, columns=data_index)
        else:
            return covmat

    df_rotation = pd.DataFrame(diagonal_rotation)
    df_rotation.insert(0, "eig_val", eig_vals)
    df_rotation.index = pd.Index([f"eigenmode {i}" for i in range(len(eig_vals))])
    log.info("Saving diagonal-basis rotation table")
    return df_rotation


def replica_nnseed_fitting_data_dict(replica, exps_fitting_data_dict, replica_nnseed):
    """For a single replica return a tuple of the inputs to this function.
    Used with `collect` over replicas to avoid having to perform multiple
    collects.

    See Also
    --------
    replicas_nnseed_fitting_data_dict - the result of collecting this function
    over replicas.

    """
    return (replica, exps_fitting_data_dict, replica_nnseed)


replicas_training_pseudodata = collect("training_pseudodata", ("replicas",))
replicas_validation_pseudodata = collect("validation_pseudodata", ("replicas",))
replicas_pseudodata = collect("pseudodata_table", ("replicas",))
replicas_nnseed_fitting_data_dict = collect("replica_nnseed_fitting_data_dict", ("replicas",))
groups_replicas_indexed_make_replica = collect(
    "indexed_make_replica", ("replicas", "group_dataset_inputs_by_metadata")
)

experiment_indexed_make_replica = collect(
    "indexed_make_replica", ("group_dataset_inputs_by_metadata",)
)


def diagonal_indexed_make_replica(indexed_make_replica, fitting_data_dict):
    """Rotate one group pseudodata block to the diagonal basis."""
    values = indexed_make_replica.iloc[:, 0].to_numpy()
    diag_rot = fitting_data_dict.get("data_transformation")
    rotated_values = values if diag_rot is None else diag_rot @ values
    return pd.DataFrame(rotated_values, columns=["data"])


def replica_pseudodata(
    experiment_indexed_make_replica, diagonal_indexed_make_replica, replica, diagonal_basis=True
):
    """Creates a pandas DataFrame containing the generated pseudodata.
    The index is :py:func:`validphys.results.experiments_index` and the columns
    is the replica numbers.

    Notes
    -----
    Whilst running ``n3fit``, this action will only be called if
    `fitting::savepseudodata` is `true` (as per the default setting)
    The table can be found in the replica folder i.e. <fit dir>/nnfit/replica_*/
    """
    replica_column = f"replica {replica}"

    if not diagonal_basis:
        df = pd.concat(experiment_indexed_make_replica)
        df.columns = [replica_column]
        return df

    df = diagonal_indexed_make_replica.copy()
    df.columns = [replica_column]
    df.index = pd.Index([f"eigenmode {i}" for i in range(len(df))])
    return df


@_per_replica
@table
def pseudodata_table(replica_pseudodata):
    """Save the pseudodata for the given replica.
    Deactivate by setting ``fitting::savepseudodata: False``
    from within the fit runcard.
    """
    return replica_pseudodata


@_per_replica
@table
def training_pseudodata(replica_pseudodata, replica_mask):
    """Save the training data for the given replica.
    Deactivate by setting ``fitting::savepseudodata: False``
    from within the fit runcard.

    See Also
    --------
    :py:func:`validphys.n3fit_data.validation_pseudodata`
    """
    return replica_pseudodata.loc[replica_mask[0].values]


@_per_replica
@table
def validation_pseudodata(replica_pseudodata, replica_mask):
    """Save the training data for the given replica.
    Deactivate by setting ``fitting::savepseudodata: False``
    from within the fit runcard.

    See Also
    --------
    :py:func:`validphys.n3fit_data.validation_pseudodata`
    """
    return replica_pseudodata.loc[replica_mask[1].values]


exps_masks = collect("masks", ("group_dataset_inputs_by_metadata",))
replicas_exps_masks = collect("exps_masks", ("replicas",))


@table
def replica_mask_table(replica_mask):
    """Same as ``replica_training_mask`` but with a table decorator."""
    return replica_mask


def replica_mask(exps_masks, replica, experiments_index, diagonal_basis=True):
    """Save the boolean mask used to split data into training and validation
    for a given replica as a pandas DataFrame, indexed by
    :py:func:`validphys.results.experiments_index`. Can be used to reconstruct
    the training and validation data used in a fit.

    Parameters
    ----------
    exps_tr_masks: list[list[np.array]]
        Result of :py:func:`tr_masks` collected over experiments, which creates
        the nested structure. The outer list is
        len(group_dataset_inputs_by_experiment) and the inner-most list has an
        array for each dataset in that particular experiment - as defined by the
        metadata. The arrays should be 1-D boolean arrays which can be used as
        masks.
    replica: int
        The index of the replica.
    experiments_index: pd.MultiIndex
        Index returned by :py:func:`validphys.results.experiments_index`.


    Example
    -------
    >>> from validphys.api import API
    >>> ds_inp = [
    ...     {'dataset': 'NMC_NC_NOTFIXED_P_EM-SIGMARED', 'variant': 'legacy', 'frac': 0.75},
    ...     {'dataset': 'ATLAS_TTBAR_7TEV_TOT_X-SEC', 'frac': 0.75},
    ...     {'dataset': 'CMS_Z0J_8TEV_PT-Y', 'cfac':('NRM',), 'frac': 0.75},
    ... ]
    >>> training_mask, validation_mask = API.replica_mask(
    ...     dataset_inputs=ds_inp,
    ...     replica=1,
    ...     trvlseed=123,
    ...     theoryid=40_000_000,
    ...     use_cuts="nocuts",
    ...     mcseed=None,
    ...     genrep=False,
    ...     diagonal_basis=False,
    ... )
    >>> training_mask.shape
    (343, 1)
    >>> validation_mask.shape
    (343, 1)
    """

    all_tr_masks = np.concatenate(
        [ds_mask for exp_masks in exps_masks for ds_mask in exp_masks.tr_masks]
    )
    all_vl_masks = np.concatenate(
        [ds_mask for exp_masks in exps_masks for ds_mask in exp_masks.vl_masks]
    )

    index = (
        [f"eigenmode {i}" for i in range(len(all_tr_masks))]
        if diagonal_basis
        else experiments_index
    )

    df_tr = pd.DataFrame(all_tr_masks, columns=[f"replica {replica}"], index=index)
    df_vl = pd.DataFrame(all_vl_masks, columns=[f"replica {replica}"], index=index)

    return df_tr, df_vl


def _fitting_lagrange_dict(lambdadataset):
    """Loads a generic lambda dataset, often used for positivity and integrability datasets
    For more information see :py:func:`validphys.n3fit_data_utils.positivity_reader`.

    Parameters
    ----------
    lambdadataset: validphys.core.LagrangeSetSpec
        Positivity (or integrability) set which is to be loaded.

    Examples
    --------
    >>> from validphys.api import API
    >>> positivity = {
    ...  "posdatasets": [
    ...      {"dataset": "NNPDF_POS_2P24GEV_F2U", "maxlambda": 1e6},
    ...     {"dataset": "NNPDF_POS_2P24GEV_FLL", "maxlambda": 1e6},
    ... ]
    ... }
    >>> pos = API.posdatasets_fitting_pos_dict(
    ...  positivity=positivity,
    ... theoryid=40_000_000,
    ...  use_cuts="internal"
    ... )
    >>> len(pos)
    2
    """
    integrability = isinstance(lambdadataset, IntegrabilitySetSpec)
    mode = "integrability" if integrability else "positivity"
    log.info("Loading %s dataset %s", mode, lambdadataset)
    positivity_datasets = validphys_group_extractor([lambdadataset])
    ndata = positivity_datasets[0].ndata
    return {
        "datasets": positivity_datasets,
        "trmask": np.ones(ndata, dtype=bool),
        "name": lambdadataset.name,
        "expdata": np.zeros((1, ndata)),
        "ndata": ndata,
        "positivity": True,
        "lambda": lambdadataset.maxlambda,
        "count_chi2": False,
        "integrability": integrability,
    }


def posdatasets_fitting_pos_dict(posdatasets=None):
    """Loads all positivity datasets. It is not allowed to be empty.

    Parameters
    ----------
    integdatasets: list[validphys.core.PositivitySetSpec]
        list containing the settings for the positivity sets. Examples of
        these can be found in the runcards located in n3fit/runcards. They have
        a format similar to ``dataset_input``.
    """
    if posdatasets is not None:
        return [_fitting_lagrange_dict(i) for i in posdatasets]
    log.warning("Not using any positivity datasets.")
    return None


# can't use collect here because integdatasets might not exist.
def integdatasets_fitting_integ_dict(integdatasets=None):
    """Loads the integrability datasets. Calls same function as
    :py:func:`fitting_pos_dict`, except on each element of
    ``integdatasets`` if ``integdatasets`` is not None.

    Parameters
    ----------
    integdatasets: list[validphys.core.IntegrabilitySetSpec]
        list containing the settings for the integrability sets. Examples of
        these can be found in the runcards located in n3fit/runcards. They have
        a format similar to ``dataset_input``.

    Examples
    --------
    >>> from validphys.api import API
    >>> integdatasets = [{"dataset": "NNPDF_INTEG_3GEV_XT3", "maxlambda": 1e2}]
    >>> res = API.integdatasets_fitting_integ_dict(integdatasets=integdatasets,
    ...   theoryid=40_000_000,
    ...   use_cuts="internal")
    >>> len(res), len(res[0])
    (1, 9)

    """
    if integdatasets is not None:
        return [_fitting_lagrange_dict(i) for i in integdatasets]
    log.warning("Not using any integrability datasets.")
    return None
