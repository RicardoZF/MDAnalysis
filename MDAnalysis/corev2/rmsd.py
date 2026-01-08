import sys
import os
import argparse
import mdtraj as mt
import numpy as np
import pandas as pd
from collections.abc import Iterable

from MDAnalysis.corev2.load import load_dcd
from MDAnalysis.corev2.plot import anal_polt, time_label
from MDAnalysis.utils.util import argument, nptocsv

def anal_rmsd(dcd: str, top: str, nt: int = 10, atomtype: str = "name CA", outdpath='output/', is_protein=True) -> np.ndarray:
    os.makedirs(outdpath, exist_ok=True)
    trajs = load_dcd(dcd, top=top, nt=nt,is_protein=is_protein)

    if isinstance(traj, Iterable):
        rmsds = np.empty(0)
        for i, traj in enumerate(trajs):
            if i == 0:
                reference=traj[0]
            traj.superpose(reference=reference)
            rmsd = mt.rmsd(target=traj, reference=reference, frame=0, atom_indices=traj.topology.select(atomtype), precentered=True)
            rmsds = np.concatenate((rmsds, rmsd))

    else:
        traj.superpose(reference=traj[0])
        rmsds = mt.rmsd(target=traj, reference=traj, frame=0, atom_indices=traj.topology.select(atomtype), precentered=True)

    return rmsds

def main(dcd, top, nt: int = 10, outdpath='output/', dpi=1000, is_protein=True):
    rmsds = anal_rmsd(dcd, top, nt=nt, outdpath=outdpath, is_protein=is_protein)
    # save csv
    times = time_label(rmsds.shape[0], nt)
    csv_data = np.c_[rmsds, times]
    csv_path = os.path.join(outdpath, 'rmsd.csv')
    header=( 'RMSD (nm)', 'Time (ns)')
    nptocsv(csv_data, csv_path, header=header)

    anal_polt('rmsd', plot_args=(times, rmsds), xlabel='Simulation Time (ns)', ylabel='RMSD (nm)',
             out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':
        
    args = argument()
    main(args.traj, args.top, nt=args.nt, outdpath=args.od, is_protein=args.isprot, dpi=args.dpi)
    

