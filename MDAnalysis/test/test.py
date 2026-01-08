import os
import sys
import subprocess as sp
import numpy as np
import itertools
import mdtraj
import argparse
from MDAnalysis.core.load import load_dcd
from MDAnalysis.core.distances import _distance


mdtraj.compute_phi
def compute_center_of_residue(traj, resindex):

    atoms = traj.topology.select(f'residue resindex')
    np.array([xyz.mean(axis=0) for xyz in traj.xyz[:, atoms]])


def compute_distances_of_center():
    pass

def main(top):
    """
    ----------
    Params
    top (str, required): Pass in either the path to a topology, amber is .prmtop. gromacs is .gro .
    traj (str, required): Filename or list of filenames containing trajectory files of a single format.

    """
    print('step1.  compute center of geometry')
    # get aromatic rings index
    traj = load_dcd(traj, top=top)

    residue_indices = [i.index for i in traj.topology.residues if str(i).startswith(('TRP', 'HIS', 'TYR', 'PHE'))]

