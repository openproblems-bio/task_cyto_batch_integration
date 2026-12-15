import numpy as np


def _randomize_features(X, rng, partition=None):
    """
    Return a shuffled marker expression matrix.

    The idea is that each cell gets the marker expression of another cell picked at random.
    When partition parameter is specified, cells are only shuffled with the same partition.
    In other words, a cell will only get the marker expression of another cell from the same partition, e.g., batch.

    Taken and adapted from OpenProblems v1:
        https://github.com/openproblems-bio/openproblems/blob/acf5c95a7306b819c4a13972783433d0a48f769b/openproblems/tasks/_batch_integration/_common/methods/baseline.py#L13

    Args:
        X: (cells, markers) expression matrix to shuffle.
        rng: NumPy random generator, e.g. from np.random.default_rng(seed).
            Pass the same generator to every call in a run if you want
            all shuffling within that run to use the same seed (and generator).
        partition: (cells,) group label for each cell, e.g., batch.
            If None, all cells in X are shuffled, so a cell can get marker expression
            from another cell within X.

    Returns:
        (cells, markers) copy of X with its rows shuffled within each partition.
    """
    X_out = X.copy()
    if partition is None:
        partition = np.full(X.shape[0], 0)
    else:
        partition = np.asarray(partition)
    for partition_name in np.unique(partition):
        partition_idx = np.argwhere(partition == partition_name).flatten()
        X_out[partition_idx] = X[rng.permutation(partition_idx)]
    return X_out
