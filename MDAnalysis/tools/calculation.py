import numpy as np


def rmsd_distance(x, y):
    return np.sqrt(np.mean((x - y) ** 2))
