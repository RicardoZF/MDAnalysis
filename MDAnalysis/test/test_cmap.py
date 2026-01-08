import math


def switchFuction(self, x, d0=7.0, m=12, n=6):
    """Implement a rational switch function
    to enable a smooth transition
    Parameters
    ----------
    x : float
        the input distance value
    d0 : float
        the distance cutoff, it is usually 2 times of
        the real distance cutoff
    m : int
        the exponential index of higher order
    n : int
        the exponential index of lower order
    Returns
    -------
    switched_dist : float
        the switched continuous distance
    Notes
    -----
    the function is like:
      s= [1 - (x/d0)^6] / [1 - (x/d0)^12]
    d0 is a cutoff, should be twice larger than the distance cutoff
    """
    count = 0.0
    try:
        count = (1.0 - math.pow((x / d0), n)) / (1.0 - math.pow((x / d0), m))
    except ZeroDivisionError:
        print("Divide by zero, ", x, d0)

    return count


def generate_cmap(dist, shape='array', switch=False):
        """Calculate atom cmap data.

        Parameters
        ----------
        shape: str,
            the type of cmap output, array like or matrix like.
            Default is array. Options are: array, matrix
        switch: bool, default is False
            apply a switch function to the contact map calculation

        Returns
        -------
        self: the instance itself

        """
        if not self.distmtx_computed_:
            self.distance_matrix()

        # if not self.cmap_computed_:
        if switch:
            vf = np.vectorize(switchFuction)

            cmap = vf(dist, d0= cutoff*2.0)
        else:
            cmap = (dist_ <= cutoff) * 1.0

        if shape == "array":
            pass
        elif shape == "matrix":
            cmap = cmap.reshape((cmap.shape[0], self.atom_group_a.shape[0],
                                 self.atom_group_b.shape[0]))
        else:
            pass

        # self.cmap_ = cmap
        # self.cmap_computed_ = True

        return cmap
