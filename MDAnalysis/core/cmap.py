import os
import sys
import argparse
import itertools
import matplotlib.pyplot as plt
import mdtraj as md


def main(topf, trajf, cutoff=0.8, output='output', dpi=1000):
    os.makedirs(output, exist_ok=True)

    # calculate cmap
    traj = md.load(trajf, top=topf)
    residues = [r.index for r in traj.top.residues if not r.is_water]
    residue_pairs = list(itertools.product(residues, residues))
    dist, residue_pairs = md.compute_contacts(traj, contacts=residue_pairs, scheme='closest-heavy')
    dist = dist.reshape((dist.shape[0], len(residues), len(residues)))
    cmap = ((dist < cutoff) * 1.0).mean(axis=0)

    # plot cmap
    png_path = os.path.join(output, 'cmap.png')
    plt.imshow(cmap)
    plt.colorbar(label='contact ratio')
    plt.savefig(png_path, dpi=dpi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-o', '--output', type=str, default='output/', help='Output, string. A directory for save output.[default: output]')
    parser.add_argument('-c', '--cutoff', type=int, default=0.8, help="Distance Cutoff for determining contacts, unit is nanometer. [default: 0.8]")
    parser.add_argument('--dpi', type=int, default=1000, help='A dpi for png. [default: 1000]')

    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
        
    main(topf=args.topf, trajf=args.trajf, cutoff=args.cutoff, output=args.output, dpi=args.dpi)