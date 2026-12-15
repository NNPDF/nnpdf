"""
Test the losses layers
"""

import numpy as np

from n3fit.layers import losses

from .test_backend import DIM, are_equal

ARR1 = np.random.rand(DIM)
ARR2 = np.random.rand(DIM)
C = np.random.rand(DIM, DIM)
INVCOVMAT = np.linalg.inv(C @ C.T)


# Tests loss functions
def test_l_invcovmat():
    loss_f = losses.LossInvcovmat(INVCOVMAT, ARR1)
    # Add a replica and batch dimension to T2
    result = loss_f(np.expand_dims(ARR2, [0, 1]))
    y = ARR1 - ARR2
    tmp = np.dot(INVCOVMAT, y)
    reference = np.dot(y, tmp)
    are_equal(result, reference, threshold=1e-4)


def test_l_invcovmat_diagonal():
    replicas = 3
    diagonals = np.random.rand(replicas, DIM) + 0.5
    data = np.random.rand(replicas, DIM)
    pred = np.random.rand(1, replicas, DIM)
    mask = [True] * (DIM - 1) + [False]
    reference = np.einsum(
        "ri, ri, ri -> r", (data - pred[0]) * mask, diagonals, (data - pred[0]) * mask
    )
    dense = np.stack([np.diag(d) for d in diagonals])
    for loss_f in [
        losses.LossInvcovmat(diagonals, data, mask, diagonal=True),
        losses.LossInvcovmat(dense, data, mask),
    ]:
        are_equal(loss_f(pred), reference, threshold=1e-4)


def test_l_invcovmat_expdiagonal():
    covmat = np.random.rand(DIM) + 0.5
    pred = np.expand_dims(ARR2, [0, 1])
    loss_1d = losses.LossInvcovmat(1 / covmat, ARR1, covmat=covmat)
    loss_2d = losses.LossInvcovmat(np.diag(1 / covmat), ARR1, covmat=np.diag(covmat))
    are_equal(loss_1d(pred), loss_2d(pred), threshold=1e-4)
    for loss_f in [loss_1d, loss_2d]:
        loss_f.add_covmat(C @ C.T)
    are_equal(loss_1d(pred), loss_2d(pred), threshold=1e-4)


def test_l_positivity():
    alpha = 1e-7
    loss_f = losses.LossPositivity(alpha=alpha)
    result = loss_f(np.expand_dims(ARR2, [0, 1]))

    def elu_sum(yarr_in):
        """Applies Exponential Linear Unit
        to an array and sums it up"""
        yarr = -yarr_in
        res = 0.0
        for y in yarr:
            if y > 0:
                res += y
            else:
                res += alpha * (np.exp(y) - 1)
        return res

    reference = elu_sum(ARR1)
    are_equal(result, reference)
