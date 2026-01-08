import os
import sys
import os.path as osp
import argparse
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np


def main(topf, trajf, start=None, end=None, stride=None, output='output', index0=1, dpi=500):
    
    os.makedirs(output, exist_ok=True)

    # calculate cmap
    traj = md.load(trajf, top=topf, stride=stride)
    if start:
        traj = traj[start-1:]
    
    if end:
        traj = traj[:end]
    
    print(traj)
    
    ca_ndx = traj.top.select("name CA")
    traj.superpose(reference=traj[0], atom_indices=ca_ndx)
    rmsf = md.rmsf(traj, None, atom_indices=ca_ndx)
    rmsf = rmsf * 10
    # xvalue = np.arange(index0, rmsf.size+index0)
    
    with open(osp.join(output, "rmsf"), 'w') as f:
        for ndx, num in enumerate(rmsf):
            f.write("{},{:.4f}\n".format(index0+ndx, num))
    # np.set_printoptions(suppress=True)
    # csv_data =np.c_[np.arange(index0, rmsf.size+index0), rmsf]
    # csv_path = os.path.join(outdpath, 'rmsf')
    # pd.DataFrame(csv_data).to_csv(csv_path, header=('ResidueIndex', 'RMSF (angstrom)'), index=False, sep='\t')
    
    # plot rmsf
    plt.figure(figsize=(6, 6), dpi=dpi)
    plt.plot(range(index0, rmsf.size+index0), rmsf)
    plt.xlabel('Residue Index', size=14)
    plt.ylabel('RMSF (Å)', size=14)
    plt.grid()
    plt.savefig(osp.join(output, "rmsf.png"))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-o', '--output', type=str, default='output/', help='Output, string. A directory for save output.[default: output]')
    parser.add_argument('--stride', type=int, default=None, help="Only read every stride-th frame. [default: None]")
    parser.add_argument('--start', type=int, default=None, help="First frame to analyze. [default: None]")
    parser.add_argument('--end', type=int, default=None, help="Last frame to analyze. [default: None]")
    parser.add_argument('--index0', type=int, default=1, help='Int. Option, Output residue index start with index0.[default: 1]')
    parser.add_argument('--dpi', type=int, default=500, help='A dpi for png. [default: 500]')

    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
        
    main(topf=args.topf, trajf=args.trajf, start=args.start, end=args.end, stride=args.stride, output=args.output, index0=args.index0, dpi=args.dpi)
