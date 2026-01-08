import os, sys
import os.path as osp
import argparse
import numpy as np
import matplotlib.pyplot as plt
import mdtraj


def main(topf, trajf, atom1, atom2, cutoff, start=None, end=None, stride=None, output='output', index0=1, dpi=500):
    
    os.makedirs(output, exist_ok=True)

    traj = mdtraj.load(trajf, top=topf, stride=stride)
    if start:
        t = traj[start-1:]
    
    if end:
        t = traj[:end]
    print(t)
    
    atom1_ndx = None
    atom2_ndx = None
    
    try:
        atom1_ndx = int(atom1)
        atom2_ndx = int(atom2)
    except:
        for atom in t.top.atoms:
            chain_id = str(atom.residue.chain.chain_id)
            residue = str(atom.residue)
            atom_name = str(atom.name)
            mdatom = chain_id+residue+atom_name 
            if mdatom == atom1:
                atom1_ndx = atom.index
            if mdatom == atom2:
                atom2_ndx = atom.index

    if atom1_ndx and atom2_ndx:
        atts_distances = mdtraj.compute_distances(t, [(atom1_ndx, atom2_ndx)])
        np.savetxt(osp.join(output, "atts.list"), atts_distances, fmt='%.4f',delimiter="\n")
        
        plt.figure(figsize=(6, 6), dpi=500)
        plt.plot(atts_distances)
        plt.savefig(osp.join(output, "atts.png"))

        atts_prob = np.where(atts_distances<cutoff)[0].size / atts_distances.size
        print("Attack state probability: ", atts_prob)
        np.savetxt(osp.join(output, "atts.prop"), [atts_prob], fmt='%.4f',delimiter="\n")
        
        
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-a1', '--atom1', type=str, required=True, help='Input, string. The one of two atoms of attacks state. \
                        It composed of chain id, residue name, residue id and atom name, such as "AGLU1CA". \
                        Also, it support atom index that start by 0.')
    parser.add_argument('-a2', '--atom2', type=str, required=True, help='Input, string. The other one of two atoms of attacks state,  in the same format as atom1')
    parser.add_argument('-c', '--cutoff', type=float, required=True, help='Input, float. Determine the cutoff distance for the attack state.')
    parser.add_argument('-o', '--output', type=str, default='output/', help='Output, string. A directory for save output.[default: output]')
    parser.add_argument('--stride', type=int, default=None, help="Only read every stride-th frame. [default: None]")
    parser.add_argument('--start', type=int, default=None, help="First frame to analyze. [default: None]")
    parser.add_argument('--end', type=int, default=None, help="Last frame to analyze. [default: None]")
    parser.add_argument('--dpi', type=int, default=500, help='A dpi for png. [default: 500]')
 
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
        
    main(topf=args.topf, trajf=args.trajf, atom1=args.atom1, atom2=args.atom2, cutoff=args.cutoff, 
         start=args.start, end=args.end, stride=args.stride, output=args.output, dpi=args.dpi)
