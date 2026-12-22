"""
DIS layer

This layer produces a DIS observable, which can consists of one or more fktables.
The rationale behind this layer is to keep all required operation in one single place
such that is easier to optimize or modify.
"""

import numpy as np

from n3fit.backends import operations as op

from .observable import Observable


class DIS(Observable):
    """
    The DIS class receives a list of active flavours and a fktable
    and prepares a layer that performs the convolution of said fktable with
    the incoming pdf.

    The fktable is expected to be rank 3 (ndata, xgrid, flavours)
    while the input pdf is rank 4 of shape (batch_size, replicas, xgrid, flavours)
    """

    def gen_mask(self, basis):
        """
        Receives a list of active flavours and generates a boolean mask tensor

        Parameters
        ----------
            basis: list(int)
                list of active flavours

        Returns
        -------
            mask: tensor
                rank 1 tensor (flavours)
        """
        if basis is None:
            self.basis = np.ones(self.nfl, dtype=bool)
        else:
            basis_mask = np.zeros(self.nfl, dtype=bool)
            for i in basis:
                basis_mask[i] = True
        return op.numpy_to_tensor(basis_mask, dtype=bool)

    def pad_fk(self, fk, mask):
        """
        Combine an fk table and a mask into an fk table padded with zeroes for the inactive
        flavours, to be contracted with the full PDF.

        Parameters
        ----------
            fk: tensor
                FK table of shape (ndata, active_flavours, x)
            mask: tensor
                mask of shape (flavours, active_flavours)

        Returns
        -------
            padded_fk: tensor
                masked fk table of shape ndata, x, flavours)
        """
        return op.einsum('nFx, fF -> nxf', fk, mask)

    def build(self, input_shape):
        super().build(input_shape)
        self.compute_observable = compute_dis_observable


def compute_dis_observable(pdf, padded_fk):
    """
    Contract masked fk table with PDF.

    Parameters
    ----------
        pdf: list[tensor]
            list of pdf of shape (batch=1, replicas, xgrid, flavours)
        padded_fk: tensor
            masked fk table of shape (ndata, xgrid, flavours)

    Returns
    -------
        tensor
            observable of shape (batch=1, replicas, ndata)
    """
    return op.tensor_product(pdf[0], padded_fk, axes=[(2, 3), (1, 2)])
