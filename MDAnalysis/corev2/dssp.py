import math
import sys
from collections.abc import Iterable
import argparse
import numpy as np
import mdtraj
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D

from MDAnalysis.core.plot import make_plot_file
from MDAnalysis.corev2.load import load_dcd
from MDAnalysis.utils.util import argument


def anal_dssp(traj, residues=None):
    """Compute Dictionary of protein secondary structure (DSSP) secondary structure assignments

    Parameters
    ----------
    traj: md.Trajectory
    residues (list): Range residues queries,from start to end. eg.[10, 50]

    Returns
    -------
    tuple (see, traj): Returned data.

    sse : np.ndarray, shape=(n_frames, n_residues), dtype=S1
        The assignments is a 2D array of character codes (see below), giving
        the secondary structure of each residue in each frame.

    Notes
    -----
    The DSSP assignment codes are:

       - 'H' : Alpha helix
       - 'B' : Residue in isolated beta-bridge
       - 'E' : Extended strand, participates in beta ladder
       - 'G' : 3-helix (3/10 helix)
       - 'I' : 5 helix (pi helix)
       - 'T' : hydrogen bonded turn
       - 'S' : bend
       - ' ' : Loops and irregular elements

    """


    if isinstance(residues, list):
        traj = traj.atom_slice(traj.topology.select(f'resid {residues[0]} to {residues[1]}'))

    sse = mdtraj.compute_dssp(traj, simplified=False)
    return sse


# Matplotlib needs numbers to assign colors correctly
def sse_to_num(sse):
    num = np.empty(sse.shape, dtype=int)
    num[sse == ' '] = 0
    num[sse == 'E'] = 1
    num[sse == 'B'] = 2
    num[sse == 'S'] = 3
    num[sse == 'T'] = 4
    num[sse == 'H'] = 5
    num[sse == 'G'] = 6
    num[sse == 'I'] = 7
    return num


def plot_dssp(sse, out_dpath='output/', dpi=1000, nt=10):
    # SSE colormap
    color_assign = {
        r"coil": "white",
        r"$\beta$-sheet": "red",
        r"$\beta$-bridge": "black",
        r"bend": "green",
        r"turn": "yellow",
        r"$\alpha$-helix": "blue",
        r"$3_{10}$-helix": "gray",
        r"$\pi$-helix": "purple",
    }
    cmap = colors.ListedColormap(color_assign.values())

    fig = plt.figure(figsize=(8.0, 6.0))
    plt.imshow(sse.T, cmap=cmap, origin='lower')
    plt.xlabel("Time / ps")
    plt.ylabel("Residue")
    n_frames = sse.shape[0]
    ticks = np.arange(0, n_frames, math.ceil(n_frames/10))
    if nt:
        plt.xticks(ticks, ticks*2*nt)
    else:
        plt.xticks(ticks, ticks*2)
    # Custom legend below the DSSP plot
    custom_lines = [
        Line2D([0], [0], color=cmap(i), lw=4) for i in range(len(color_assign))
    ]
    plt.legend(
        custom_lines, color_assign.keys(), loc="upper center",
        bbox_to_anchor=(0.5, -0.25), ncol=len(color_assign), fontsize=8
    )
    plt.tight_layout()
    plt_path = make_plot_file('dssp', out_dpath=out_dpath)
    plt.savefig(plt_path, dpi=dpi)
    plt.show()
    plt.close(fig)
    return plt_path


def main(dcd, top, residues=None, nt: int = 10, outdpath='output/', dpi=1000, is_protein=True):
    traj = load_dcd(dcd, top=top, nt=nt, is_protein=is_protein)

    print('[INFO] Step 1. Compute DSSP')
    if isinstance(traj, Iterable):
        sses = np.concatenate([anal_dssp(t, residues=residues) for t in traj])
    else:
        sses = anal_dssp(traj, residues=residues)

    print('[INFO] Step 2. Mdtraj DSSP To Numbers')
    sses = sse_to_num(sses)
    print('[INFO] Step 3. Plot DSSP')
    plot_dssp(sses, out_dpath=outdpath, dpi=dpi, nt=nt)


if __name__ == '__main__':

    args = argument()
    residues = args.res.split(',') if args.res else None
    main(args.traj, args.top, nt=args.nt, outdpath=args.od, is_protein=args.isprot, dpi=args.dpi, residues=residues)
    