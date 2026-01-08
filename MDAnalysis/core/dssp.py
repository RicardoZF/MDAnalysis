import math
import sys
import argparse
import numpy as np
import mdtraj
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D

from MDAnalysis.core.plot import make_plot_file
from MDAnalysis.core.load import load_dcd


def anal_dssp(dcd:str, top:str, residues=None):
    """Compute Dictionary of protein secondary structure (DSSP) secondary structure assignments

    Parameters
    ----------
    dcd (str): Trajectory file.
    top (str): Topology file.
    residues (list): Range residues queries,from start to end. eg.[10, 50]

    Returns
    -------
    tuple (see, traj): Returned data.

    sse : np.ndarray, shape=(n_frames, n_residues), dtype=S1
        The assignments is a 2D array of character codes (see below), giving
        the secondary structure of each residue in each frame.
    traj: md.Trajectory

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

    traj = load_dcd(dcd, top=top)

    if isinstance(residues, list):
        traj = traj.atom_slice(traj.topology.select(f'resid {residues[0]} to {residues[1]}'))

    sse = mdtraj.compute_dssp(traj, simplified=False)
    return sse, traj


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


def plot_dssp(sse, traj, out_dpath='output/', dpi=1000):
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
    ticks = np.arange(0, len(traj), math.ceil(len(traj)/10))
    plt.xticks(ticks, traj.time[ticks].astype(int))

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
    # plt.show()
    plt.close(fig)
    return plt_path


def main(traj, top, residues=None, out_dpath='output/', dpi=1000):
    print('[INFO] Step 1. Compute DSSP')
    sse, traj = anal_dssp(traj, top, residues=residues)
    print('[INFO] Step 2. Mdtraj DSSP To Numbers')
    sse = sse_to_num(sse)
    print('[INFO] Step 3. Plot DSSP')
    plot_dssp(sse, traj=traj, out_dpath=out_dpath, dpi=dpi)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory.')
    parser.add_argument('-top', type=str, help='Input, string. A topology file.')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output.\n'
                                                                 'default output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')
    parser.add_argument('-res', type=str, default='', help="Input,string. Range residues queries for dssp.\n"
                                                            "Default is \"\"")

    args = parser.parse_args()

    if len(sys.argv) < 3:
        parser.print_help()

    residues = args.res.split(',') if args.res else None

    main(args.traj, args.top, residues=residues, out_dpath=args.od, dpi=args.dpi)
