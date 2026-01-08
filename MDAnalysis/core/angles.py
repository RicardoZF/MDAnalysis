import argparse
import matplotlib.pyplot as plt
import mdtraj as mt
import numpy as np
import pandas as pd
import sys

from MDAnalysis.core.load import load_dcd
from MDAnalysis.core.plot import make_plot_file


def compute_angles(traj_file: str, top: str, angle_index: list) \
        -> tuple((mt.Trajectory, np.array)):
    """calculate angles between three atoms for a trajectory
    Parameters
    ----------
    traj_file: str. trajectory file abs path
    top: str. topology file abs path
    angle_index: list, shape=[n, 3]
        the atom indices for angle calculations
    Returns
    -------
    tuple (traj, angles): Returned data.

    angles: ndarray, shape=[N, M]
        angles, N is number of frames, M is the number
        of the angles per frame. The angles are in radians
    """
    traj = load_dcd(traj_file, top=top, nt=None)
    angle_index = np.array(angle_index).reshape((-1, 3))
    angles = mt.compute_angles(traj, angle_indices=angle_index)
    return traj, angles


def compute_dihedral_angles(traj_file: str, top: str, angle_index: list)\
        -> tuple((mt.Trajectory, np.array)):
    """calculate dihedral angles between four atoms for a trajectory
     Parameters
     ----------
     traj_file: str. dcd file abs path
     top: str. topology file abs path
     angle_index: list, shape=[n, 4]
         the atom indices for angle calculations
     Returns
     -------
     tuple (traj, angles): Returned data.

     angles: np.ndarray, shape=[N, M]
         angles, N is number of frames, M is the number
         of the angles per frame
     """

    traj = load_dcd(traj_file, top=top, nt=None)
    angle_index = np.array(angle_index).reshape((-1, 4))
    angles = mt.compute_dihedrals(traj, angle_index)
    return traj, angles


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


def main(angle_type, traj_file, top, angle_index, od, dpi):
    """Main trajectory angles/dihedral_angles analysis.

    Args:
        traj_file (str): trajectory file path.
        top (str): topology file path.
        angle_index (list): the atom indices for angles/dihedral_angles calculations
        out_dpath (str, optional): [description]. Defaults to 'output/'.
        dpi (int, optional): [description]. Defaults to 1000.
    """

    # Compute angles/dihedral_angles
    if angle_type == 'angle1':
        traj, angles = compute_angles(traj_file, top, angle_index)
        ylabel = 'Angle (°)'
    else:
        traj, angles = compute_dihedral_angles(traj_file, top, angle_index)
        ylabel = 'Dihedral Angle (°)'
    # Convert angles from radians to degrees
    angles = np.rad2deg(angles)
    # print(angles.shape)
    # Plot
    polt_angles(angle_type, plot_args=(np.arange(angles.shape[0])*0.002, angles), xlabel='Simulation Time (ns)',
                ylabel=ylabel, out_dpath=od, dpi=dpi)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory')
    parser.add_argument('-top', type=str, help='Input, string. A topology file')
    parser.add_argument('-a', type=str, default='angle1',
                        help='Input, string. Select compute angles or dihedral_angles.'
                             'option angle1(angles) or angle2(dihedral_angles)\n'
                             'Default is angle1')
    parser.add_argument('-ai', type=str, nargs="+", help='Input, string. The atom indices for '
                                                         'compute angles-need 3 atom'
                                                         'or compute dihedral_angles-need 4 atom')
    parser.add_argument('-od', type=str, default='output/',
                        help='Output, string. A directory for save output\n'
                             'Default is output/')
    parser.add_argument('-dpi', type=int, default=1000, help='Int. A dpi for png. Default 1000.')                                                                                                   

    args = parser.parse_args()

    angle_index = [i.split(',') for i in args.ai] if args.ai else None
    if len(sys.argv) < 4 or args.a not in ('angle1', 'angle2') or angle_index is None:
        parser.print_help()
        sys.exit(0)


    main(angle_type=args.a, traj_file=args.traj, top=args.top,
         angle_index=angle_index, od=args.od, dpi=args.dpi)
