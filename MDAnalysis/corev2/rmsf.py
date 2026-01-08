import sys
import argparse
import numpy as np
import os
from collections.abc import Iterable

from MDAnalysis.corev2.load import load_dcd
from MDAnalysis.corev2.plot import anal_polt
from MDAnalysis.utils.util import argument, nptocsv


def rmsf_xyzs(traj, reference, n_residues, xyzs=[], atomtype: str = "name CA"):
    traj.superpose(reference=reference)
    for i in range(n_residues):
        atom_indices = traj.topology.select(f'resid {i} and {atomtype}')
        if len(xyzs) > i:
            xyzs[i] = np.append(xyzs[i], traj.xyz[:, atom_indices], axis=0)
        else:
            xyzs.append(traj.xyz[:, atom_indices])
    return xyzs

def main(dcd, top,  outdpath='output/', index0=1, dpi=1000, nt: int = 10, is_protein=True):
    os.makedirs(outdpath, exist_ok=True)
    traj = load_dcd(dcd, top=top, nt=nt, is_protein=is_protein)
    xyzs = []
    if isinstance(traj, Iterable):
        for i, t in enumerate(traj):
            if i == 0:
                reference = t[0]
                n_residues = reference.topology.n_residues
            xyzs = rmsf_xyzs(t, reference, n_residues, xyzs=xyzs)
    else:
        reference=traj[0]
        n_residues = traj.topology.n_residues
        xyzs = rmsf_xyzs(traj, reference, n_residues, xyzs=xyzs)

    rmsfs = [np.sum(np.std(xyz, axis=0)**2)**0.5 for xyz in xyzs]

    np.set_printoptions(suppress=True)

    range_indices = np.arange(index0,len(rmsfs)+index0)
    header=('Residue Index', 'RMSF (nm)')   
    csv_data =np.c_[range_indices, np.array(rmsfs)]
    csv_path = os.path.join(outdpath, 'rmsf.csv')

    nptocsv(csv_data, csv_path, header=header)

    anal_polt('rmsf', plot_args=(range_indices, rmsfs), xlabel=header[0], ylabel=header[1],
              out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':

    args = argument()
    main(args.traj, args.top, outdpath=args.od, index0=args.index0, dpi=args.dpi, nt=args.nt, is_protein=args.isprot)