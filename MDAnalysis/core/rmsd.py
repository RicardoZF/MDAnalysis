import sys
import os
import argparse
import mdtraj as mt
import numpy as np
import pandas as pd
from MDAnalysis.core.plot import anal_polt


def anal_rmsd(dcd: str, top: str, nt: int = 10, atomtype: str = "name CA", outdpath='output/') -> np.ndarray:
    os.makedirs(outdpath, exist_ok=True)
    traj = mt.load(dcd, top=top, stride=nt)
    # traj = mt.load(dcd, top=top, stride=None)
    traj.superpose(reference=traj[0])
    rmsd = mt.rmsd(target=traj, reference=traj, frame=0, atom_indices=traj.topology.select(atomtype), precentered=True)

    # save csv
    csv_data = np.c_[rmsd, np.arange(1,rmsd.shape[0]+1)*0.02]
    csv_path = os.path.join(outdpath, 'rmsd.csv')
    pd.DataFrame(csv_data).to_csv(csv_path, header=( 'RMSD (nm)', 'Time (ns)'), sep='\t')
    return rmsd

def main(dcd, top, nt: int = 10, outdpath='output/', dpi=1000):
    rmsd = anal_rmsd(dcd, top, nt=nt, outdpath=outdpath)
    anal_polt('rmsd', plot_args=(np.arange(1,rmsd.shape[0]+1)*0.02, rmsd), xlabel='Simulation Time (ns)', ylabel='RMSD (nm)',
              out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory')
    parser.add_argument('-top', type=str, help='Input, string. A topology file')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output\n'
                                                                 'default output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')

    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()

    main(args.traj, args.top, outdpath=args.od)
    # rmsd = anal_rmsd(args.traj, args.top, outdpath=args.od)
    # anal_polt('rmsd', plot_args=(np.arange(rmsd.shape[0])*0.02, rmsd), xlabel='Simulation Time (ns)', ylabel='RMSD (nm)',
            #   out_dpath=args.od, dpi=args.dpi)
