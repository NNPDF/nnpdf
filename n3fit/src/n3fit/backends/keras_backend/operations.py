"""
This module contains the list of operations that can be used within the
``call`` method of the ``n3fit`` layers as well as operations that can
act on layers.

This includes an implementation of the NNPDF operations on fktable in the keras
language (with the mapping ``c_to_py_fun``) into Keras ``Lambda`` layers.

The rest of the operations in this module are divided into four categories:

numpy to tensor:
    Operations that take a numpy array and return a tensorflow tensor

layer to layer:
    Operations that take a layer and return another layer

tensor to tensor:
    Operations that take a tensor and return a tensor

layer generation:
    Instantiate a layer to be applied by the calling function

Most of the operations in this module are just aliases to the backend
(Keras in this case) so that, when implementing new backends, it is clear
which operations may need to be overwritten.
For a few selected operations, a more complicated wrapper to e.g., make
them into layers or apply some default, is included.

Note that tensor operations can also be applied to layers as the output of a layer is a tensor
equally operations are automatically converted to layers when used as such.
"""

from keras import backend as K
from keras import ops as Kops
from keras.layers import Input
import numpy as np

from validphys.convolution import OP

# The following operations are either loaded directly from keras and exposed here
# or the name is change slightly (usually for historical or collision reasons,
# e.g., our logs are always logs or we were using the tf version in the past)

# isort: off
from keras.ops import (
    absolute,
    clip,
    einsum,
    expand_dims,
    leaky_relu,
    elu,
    shape,
    reshape,
    nan_to_num,
    matmul,
    repeat,
    split,
    sum,
    tanh,
    transpose,
)
from keras.ops import log as op_log
from keras.ops import power as pow
from keras.ops import take as gather
from keras.ops import tensordot as tensor_product

from .internal_state import kback

# isort: on

# Backend dependent generic functions (that may be used by other functions)
if kback == "torch":
    import torch

    tensor_to_numpy_or_python = lambda x: x.detach().cpu().numpy()
    decorator_compiler = lambda f: f

elif kback == "jax":
    tensor_to_numpy_or_python = lambda x: np.array(x.block_until_ready())
    decorator_compiler = lambda f: f
elif kback == "tensorflow":
    tensor_to_numpy_or_python = lambda x: x.numpy()
    import tensorflow as tf

    decorator_compiler = tf.function

dict_to_numpy_or_python = lambda ret: {k: tensor_to_numpy_or_python(i) for k, i in ret.items()}
variable_to_numpy = lambda x: tensor_to_numpy_or_python(x.value)


# NNPDF operations
def c_to_py_fun(op_name, name="dataset"):
    """
    Map the NNPDF operations to Keras layers
    NNPDF operations are defined in :py:func:`validphys.convolution.OP`

    Parameters
    ----------
        op_name: str
            A string defining the operation name
    """
    try:
        operation = OP[op_name]
    except KeyError as e:
        raise ValueError(f"Operation {op_name} not recognised") from e

    def operate_on_tensors(tensor_list):
        return operation(*tensor_list)

    return operate_on_tensors


# f(x: numpy) -> y: tensor
def numpy_to_tensor(ival, **kwargs):
    """
    Make the input into a tensor
    """
    if (dtype := kwargs.get("dtype", None)) is not bool:
        dtype = K.floatx()
    return Kops.cast(ival, dtype)


# f(x: tensor) -> y: tensor
def batchit(x, batch_dimension=0, **kwarg):
    """Add a batch dimension to tensor x"""
    return Kops.expand_dims(x, batch_dimension, **kwarg)


# layer generation
def numpy_to_input(numpy_array, name=None):
    """
    Takes a numpy array and generates an Input layer with the same shape,
    but with a batch dimension (of size 1) added.

    Parameters
    ----------
        numpy_array: np.ndarray
        name: str
            name to give to the layer
    """
    batched_array = np.expand_dims(numpy_array, 0)
    shape = list(numpy_array.shape)
    # set the number of gridpoints to None, otherwise shapes don't show in model.summary
    shape[0] = None

    input_layer = Input(batch_size=1, shape=shape, name=name)
    input_layer.tensor_content = numpy_to_tensor(batched_array)
    return input_layer


def op_gather_keep_dims(tensor, indices, axis=0, **kwargs):
    """A convoluted way of providing ``x[:, indices, :]``"""
    if indices == -1:
        indices = tensor.shape[axis] - 1

    y = gather(tensor, indices, axis=axis)
    return Kops.expand_dims(y, axis=axis)


def flatten(x):
    """Flatten tensor x"""
    return reshape(x, (-1,))


def stack(tensor_list, axis=0, **kwargs):
    """Stack a list of tensors
    see full `Stack docs <https://www.tensorflow.org/api_docs/python/tf/stack>`_
    """
    return Kops.stack(tensor_list, axis=axis)


def concatenate(tensor_list, axis=-1, target_shape=None, name=None):
    """
    Concatenates a list of numbers or tensor into a bigger tensor
    If the target shape is given, the output is reshaped to said shape
    """
    concatenated_tensor = Kops.concatenate(tensor_list, axis=axis)

    if target_shape is None:
        return concatenated_tensor
    return K.reshape(concatenated_tensor, target_shape)


def scatter_to_one(values, indices, output_shape):
    """
    Like scatter_nd initialized to one instead of zero
    see full `Scatter docs <https://www.tensorflow.org/api_docs/python/tf/scatter_nd>`_
    """
    ones = Kops.ones(output_shape)
    return Kops.scatter_update(ones, indices, values)


def swapaxes(tensor, source, destination):
    """
    Moves the axis of the tensor from source to destination, as in numpy.swapaxes.
    see full `Swapaxes docs <https://numpy.org/doc/stable/reference/generated/numpy.swapaxes.html>`_
    """
    rank = len(tensor.shape)
    indices = list(range(rank))
    if source < 0:
        source += rank
    if destination < 0:
        destination += rank

    indices[source], indices[destination] = indices[destination], indices[source]

    return Kops.transpose(tensor, indices)


def tensor_splitter(itensor, split_sizes, axis=2):
    """
    Splits a tensor to a given tensor shape.

    This is a wrapper around Keras' split function which takes the indices on
    where to split, while tensorflow used to take the split sizes.
    This wrapper cannot split along the batch index (axis=0).

    Parameters
    ----------
        itensor: keras.tensor
            input tensor to be split
        split_sizes: list(int)
            size of each chunk
        axis: int
            axis along which the split will be applied

    Returns
    -------
        The split operation being applied to the input tensor
    """
    if axis < 1:
        raise ValueError("tensor_splitter wrapper can only split along non-batch dimensions")

    if len(split_sizes) == 1:
        return [itensor]

    # Indices at which to put the splits
    indices = np.cumsum(split_sizes)[:-1].tolist()
    return Kops.split(itensor, indices, axis=axis)


def nansum(x, *args, **kwargs):
    """Like np.nansum, returns the sum treating NaN as 0.0 (and inf as a very large number)."""
    return sum(nan_to_num(x), *args, **kwargs)


###############################
# Backend specialized functions
###############################
# Certain functions' performance can vary wildly between
# the different backends. Those are defined here.

if kback == "torch":

    def contiguous(x):
        return x.contiguous()

    inference = torch.no_grad()

else:

    contiguous = lambda x: x
    inference = decorator_compiler
