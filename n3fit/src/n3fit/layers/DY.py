"""
Layer for double hadronic convolution (pdf_1 x pdf_2 x fktable -> n)

The naming, `DY` is kept for historical reasons (as they were DY-like processes,
in the past dominating by far the hadron collider contributions to PDFs).

For the developers:
part of the complexity of this layer is that it needs to consider the case in which
both PDFs are different (e.g., different nuclear pdfs), and keep the FK table size
under control (since there will be many in a global PDF).
So while simplifications are possible in toy scenarios, any modification needs to be
tested in a full global PDF, possibly with asymmetric input.
"""

import numpy as np

from n3fit.backends import operations as op

from .observable import Observable


class DY(Observable):
    """
    Computes the convolution of two PDFs (the same one twice) and one fktable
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
                rank 2 tensor (flavours, flavours)
        """
        if basis is None:
            basis_mask = np.ones((self.nfl, self.nfl), dtype=bool)
        else:
            basis_mask = np.zeros((self.nfl, self.nfl), dtype=bool)
            for i, j in basis.reshape(-1, 2):
                basis_mask[i, j] = True
        return op.numpy_to_tensor(basis_mask, dtype=bool)

    def build(self, input_shape):
        super().build(input_shape)
        self.compute_observable = compute_dy_observable

    def pad_fk(self, fk, mask):
        """
        Rotate and transpose the luminosity mask and the fktable
        to align their indices such that all operations later are either A@B or A@B^t.

        A call to ``op.contiguous`` is realized, this is an identity in TF, but ensures
        the indices are contiguous in torch.

        Note: the name "pad" is kept for the time being to avoid changing codes elsewhere

        Parameters
        ----------
            fk: tensor
                FK table of shape (ndata, channels, x, y)
            mask: tensor
                luminosity mask (flavours_a, flavours_b, channels)

        Returns
        -------
            mask: tensor
                rotated luminosity (flavours_b, channels, flavours_a)
            fk: tensor
                rotated fktable (y, channels, x, ndata)
        """
        mask = op.contiguous(op.einsum("ijC->jCi", mask))
        fk = op.transpose(op.contiguous(op.einsum("nCxy->nyCx", fk)), (1, 2, 3, 0))
        return mask, fk


def compute_dy_observable(pdf, packed_fk):
    """
    Computes the convolution of the PDFs with the hadronic FK table:

        P = (pdf_b @ luminosity_mask @ pdf_a) @ fktable

    where pdf_a = pdf[0] and pdf_b = pdf[1]
    the PDF contain two extra dimensions (batch=1, replicas) which are not summed over
    and must survive all the way to the output.

    Returns
    -------
        predictions: tensor of shape (batches=1, replicas, data)
    """
    mask, fk = packed_fk
    pdfa, pdfb = pdf

    m_pb = op.tensor_product(pdfb, mask, axes=([-1], [0]))
    pp = op.einsum("bryCi,brxi->bryCx", m_pb, pdfa)
    return op.tensor_product(pp, fk, axes=([-3, -2, -1], [0, 1, 2]))
