import sys
import argparse
import numpy as np
import pandas as pd
import os

from MDAnalysis.core.load import load_dcd
from MDAnalysis.core.plot import anal_polt


def anal_rmsf(dcd, top, nt: int = 10, outdpath='output/', atomtype: str = "name CA", index0=1):
    os.makedirs(outdpath, exist_ok=True)
    traj = load_dcd(dcd, top=top, nt=nt)
    # traj = load_dcd(dcd, top, nt=None)   
    traj.superpose(reference=traj[0])
    rmsfs = []
    n_residues = traj.topology.n_residues
    # a=datetime.now()
    for i in range(n_residues):
        # 第i个氨基酸的所有原子索引数组
        atom_indices = traj.topology.select(f'resid {i} and {atomtype}')
        # atom_indices = traj.topology.select(atomtype)
        # 构造新轨迹对象-第i个氨基酸
        resid_traj = traj.atom_slice(atom_indices)
        # 计算标准差,取平均数
        rmsf = np.sum(np.std(resid_traj.xyz, axis=0)**2)**0.5
        # if i == 1:
            # print('DEBUG: traj  == ', resid_traj.xyz.shape)
        rmsfs.append(rmsf)

    # save csv
    np.set_printoptions(suppress=True)
    csv_data =np.c_[np.arange(index0,len(rmsfs)+index0), np.array(rmsfs)]
    csv_path = os.path.join(outdpath, 'rmsf.csv')
    pd.DataFrame(csv_data).to_csv(csv_path, header=('ResidueIndex', 'RMSF (nm)'), index=False, sep='\t')
    
    return rmsfs

def main(dcd, top, nt: int = 10, outdpath='output/', dpi=1000, index0=1):
    rmsfs = anal_rmsf(dcd, top, nt=nt, outdpath=outdpath, index0=index0)
    anal_polt('rmsf', plot_args=(np.arange(index0,len(rmsfs)+index0), rmsfs), xlabel='Residue Index', ylabel='RMSF (nm)',
              out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory')
    parser.add_argument('-top', type=str, help='Input, string. A topology file')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output\n'
                                                                 'default output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')
    parser.add_argument('--index0', type=int, default=1, help='Int. Option, Output residue index start with index0.\n'
                                                              'Default 1.')
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()

    main(args.traj, args.top, outdpath=args.od, index0=args.index0)
    # rmsfs = anal_rmsf(args.traj, args.top, outdpath=args.od)
    # anal_polt('rmsf', plot_args=(np.arange(1,len(rmsfs)+1), rmsfs), xlabel='Residue Index', ylabel='RMSF (nm)',
            #   out_dpath=args.od, dpi=args.dpi)
