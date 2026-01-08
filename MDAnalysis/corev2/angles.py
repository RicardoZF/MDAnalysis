import argparse
from collections.abc import Iterable
import matplotlib.pyplot as plt
import mdtraj as mt
import numpy as np
import pandas as pd
import sys

from MDAnalysis.corev2.load import load_dcd
from MDAnalysis.core.plot import make_plot_file
from MDAnalysis.utils.util import argument


def compute_angles(traj: mt.Trajectory, angle_indices: list) -> np.array:
    """calculate angles between three atoms for a trajectory
    Parameters
    ----------
    traj: md.Trajectory
    angle_indices : np.ndarray, shape=(num_angles, 3), dtype=int
       Each row gives the indices of three atoms which together make an angle.
    
    Returns
    ---------
    angles: ndarray, shape=[N, M]
        angles, N is number of frames, M is the number
        of the angles per frame. The angles are in radians
    """

    angles = mt.compute_angles(traj, angle_indices=angle_indices)
    return angles


def compute_dihedral_angles(traj: mt.Trajectory, angle_index: list) -> np.array:
    """calculate dihedral angles between four atoms for a trajectory
     Parameters
     ----------
     traj: md.Trajectory
     angle_index : np.ndarray, shape=(n_dihedrals, 4), dtype=int
        Each row gives the indices of four atoms which together make a
        dihedral angle. The angle is between the planes spanned by the first
        three atoms and the last three atoms, a torsion around the bond
        between the middle two atoms

     Returns
     -------
     angles: np.ndarray, shape=[N, M]
         angles, N is number of frames, M is the number
         of the angles per frame
     """

    angles = mt.compute_dihedrals(traj, angle_index)
    return angles


def polt_angles(name, plot_args=(), xlabel='', ylabel='', out_dpath='output/', figsize=(6, 6), dpi=1000):
    png_path = make_plot_file(name, out_dpath=out_dpath)
    lines = plot_args[1].shape[1]
    plt.figure(figsize=figsize, dpi=dpi)
    plt.plot(*plot_args)
    plt.xlabel(xlabel, size=14)
    plt.ylabel(ylabel, size=14)
    plt.ylim(-180, 180)
    plt.legend([f'{i}' for i in range(lines)])
    plt.grid()
    plt.savefig(png_path)

    return png_path


def main(traj_file, top, angle_index: list, nt: int = 10, outdpath='output/', dpi=1000, is_protein=True):
    """Main trajectory angles/dihedral_angles analysis.

    Args:
        traj_file (str): trajectory file path.
        top (str): topology file path.
        angle_index (list): the atom indices for angles/dihedral_angles calculations
        out_dpath (str, optional): [description]. Defaults to 'output/'.
        dpi (int, optional): [description]. Defaults to 1000.
    """

    # Compute angles/dihedral_angles
    print(f'INFO: angle_indices == {angle_indices}')
    print(f'INFO: step1. Compute ...')
    angle_len = len(angle_index)
    if angle_len % 3 == 0:
        angle_indices = np.array(angle_index).reshape((-1, 3))
        traj = load_dcd(traj_file, top=top, nt=nt, is_protein=is_protein)

        if isinstance(traj, Iterable):
            angles = np.concatenate([compute_angles(t, angle_indices)for t in traj])
        else:
            angles = compute_angles(traj, angle_indices)
            print(f'DEBUG: {angles.shape}')
        ylabel = 'Angle (°)'
    elif angle_len % 4 == 0:
        angle_indices = np.array(angle_index).reshape((-1, 4))
        traj = load_dcd(traj_file, top=top, nt=nt, is_protein=is_protein)
        if isinstance(traj, Iterable):
            angles = np.concatenate([compute_dihedral_angles(t, angle_indices)for t in traj])
        else:
            angles = compute_dihedral_angles(traj, angle_indices)
        ylabel = 'Dihedral Angle (°)'
    else:
        print('ERROR:  Please input angle_index number is 3 or 4.')
        sys.exit()
    # Convert angles from radians to degrees
    angles = np.rad2deg(angles)
    print(f'INFO: step2. Polt ...')
    # Plot
    name = 'angles' if angle_len % 3 == 0 else 'dihedral_angles'
    plot_args=(np.arange(angles.shape[0])*0.002*nt if nt else np.arange(angles.shape[0])*0.002, angles)
    polt_angles(name=name, plot_args=plot_args, xlabel='Simulation Time (ns)',
                ylabel=ylabel, out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':

    args = argument()
    main(args.traj, args.top, angle_index=args.ai, nt=args.nt, outdpath=args.od, is_protein=args.isprot, dpi=args.dpi)
