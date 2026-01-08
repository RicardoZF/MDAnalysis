import sys
import argparse
import itertools
import numpy as np
import mdtraj as mt

from MDAnalysis.core.load import load_dcd
from MDAnalysis.core.plot import anal_polt

def _distance(xyz, pairs):
    "Distance between pairs of points in each frame"
    delta = np.diff(xyz[:, pairs], axis=2)[:, :, 0]
    return (delta ** 2.).sum(-1) ** 0.5


def calculate_distances(dcd, top, cal='dist', is_min=1, cutoff=0.8):
    """
    calculate the distances or cmap to CA
    :param dcd: str. dcd file abs path
    :param top: str. top file abs path
    :param cal: str. chose return distances or cmap
    :param is_min: bool. whether calculate min distances
    :param cutoff: int. distance Cutoff for determining contacts
    :return:
    """
    traj = load_dcd(dcd, top=top)
    ca_atoms = traj.topology.select('name CA')
    atom_pairs = itertools.product(ca_atoms, ca_atoms)
    dist = mt.compute_distances(traj, atom_pairs=atom_pairs)
    if cal == 'dist':
        if is_min:
            dist = np.min(dist, axis=1)
        return dist
    else:
        dist = dist.reshape((dist.shape[0], ca_atoms.shape[0], ca_atoms.shape[0]))
        cmap = ((dist < cutoff) * 1.0).mean(axis=0)
        return cmap


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-a', type=str, default='dist', help='Input, string.Select analysis type.\n'
                                                             'option, dist cmap.\n'
                                                             'default is dist.')
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory')
    parser.add_argument('-top', type=str, help='Input, string. A topology file')
    parser.add_argument('-m', type=int, default=1, help='Input, int. Whether calculate min distances.\n'
                                                        'Default 1')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output.\n'
                                                                 'Default is output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')

    args = parser.parse_args()

    if len(sys.argv) < 4 or args.a not in ('dist', 'cmap'):
        parser.print_help()

    if args.a == 'dist':
        dist = calculate_distances(args.traj, args.top, cal='dist', is_min=args.m)
        anal_polt('dist', plot_args=(np.arange(len(dist)), dist), xlabel='Frames (*100ps)', ylabel='Distance (nm)', out_dpath=args.od, dpi=args.dpi)
    else:
        cmap = calculate_distances(args.traj, args.top, cal='cmap', cutoff=0.8, is_min=args.m)
        anal_polt('cmap', cmap=cmap, out_dpath=args.od, dpi=args.dpi)
