#!/user/bigfacility/Apps/miniconda3/bin/python

import sys, os
import os.path as osp
import argparse
import numpy as np
import pandas as pd
import mdtraj as md

codon = {
        'C': 'CYS',
        'D': 'ASP',
        'S': 'SER',
        'Q': 'GLN',
        'K': 'LYS',
        'I': 'ILE',
        'P': 'PRO',
        'T': 'THR',
        'F': 'PHE',
        'N': 'ASN',
        'G': 'GLY',
        'H': 'HIS',
        'L': 'LEU',
        'R': 'ARG',
        'W': 'TRP',
        'A': 'ALA',
        'V': 'VAL',
        'E': 'GLU',
        'Y': 'TYR',
        'M': 'MET'
    }

codon = {v:k for k,v in codon.items()}

amino_acid = [ 'A', 'R', 'N', 'D', 'C', 'E', 'Q', 'G', 'H', 'I',
               'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V', ]

hydrophobicity_index = {
'A':0.720171,   'R':1.100535,   'N':0.757428,   'D':0.564335,   'C':0.903278,
'E':0.903278,   'Q':0.917404,   'G':0.621928,   'H':0.951707,   'I':1.283604,
'L':1.412429,   'K':0.816215,   'M':1.197811,   'F':1.523386,   'P':1.195565,
'S':0.979162,   'T':0.691307,   'W':2.118651,   'Y':1.764722,   'V':1.764722, }

amino_acid_mass = {
'A':  71.07790, 'R': 156.18568, 'N': 114.10264, 'D': 115.02694, 'C': 103.14290, 
'E': 129.04259, 'Q': 128.12922, 'G':  57.05132, 'H': 137.13928, 'I': 113.15764, 
'L': 113.15764, 'K': 128.17228, 'M': 131.19606, 'F': 147.17386, 'P':  97.11518, 
'S':  87.07730, 'T': 101.10388, 'W': 186.20990, 'Y': 163.17326, 'V':  99.13106, }

amino_acid_type = {
'A': 'H',   'R': '+',   'N': 'P',   'D': '-',   'C': 'H', 
'E': '-',   'Q': 'P',   'G': 'H',   'H': '+/H', 'I': 'H', 
'L': 'H',   'K': '+',   'M': 'H',   'F': 'H',   'P': 'H', 
'S': 'P',   'T': 'P',   'W': 'H',   'Y': 'H',   'V': 'H', }

charge_type = {
'A': 0.,   'R': 1.,  'N': 0.,  'D': -1., 'C': 0., 
'E': -1.,  'Q': 0.,  'G': 0.,  'H': 0.5, 'I': 0., 
'L': 0.,   'K': 1.,  'M': 0.,  'F': 0.,  'P': 0., 
'S': 0.,   'T': 0.,  'W': 0.,  'Y': 0.,  'V': 0., }


def sigmoid(x, b):
    return 1 / (1 + np.exp(-x*5/b))

def _replace_bfactor(line: str = None, bfactor=0.0):
    # https://www.cgl.ucsf.edu/chimera/docs/UsersGuide/tutorials/pdbintro.html
    if line.startswith("ATOM") or line.startswith("HETATM"):
        return line[:60] + "{:6.2f}".format(bfactor) + line[66:]
    else:
        return line

def main(topf, trajf, start=None, end=None, stride=None, output='output'):
    os.makedirs(output, exist_ok=True)

    # calculate cmap
    traj = md.load(trajf, top=topf, stride=stride)
    if start:
        traj = traj[start-1:]
    
    if end:
        traj = traj[:end]
    # traj = traj.atom_slice(traj.top.select("protein"))
    seq_one = []
    residues_info = []
    aa_ndx = []
    for r in traj.top.residues:
        if codon.get(r.name) in amino_acid:
            seq_one.append(codon[r.name])
            residues_info.append(r.chain.chain_id + str(r))
            aa_ndx.extend([a.index for a in r.atoms])
    
    # print(aa_ndx[:10])
    traj = traj.atom_slice(aa_ndx)

    hydrophobicity  = np.array([hydrophobicity_index[s] for s in seq_one])
    cc_type         = np.array([charge_type[s]          for s in seq_one])

    sasa = md.shrake_rupley(traj, mode='residue').mean(axis=0)

    surf = sigmoid(sasa-0.5, 0.1)
    surf_charge  = np.multiply(surf, cc_type)
    surf_hydroph = np.multiply(surf, hydrophobicity)    
    
    _write_csv = lambda data, name: pd.DataFrame(zip(residues_info, data)).to_csv(osp.join(output, name), float_format='%.4f', header=False, index=False)
    
    _write_csv(sasa, "sasa.list")
    _write_csv(surf_charge, "surf.charge")
    _write_csv(surf_hydroph, "surf.hydroph")

    sasa_dict = dict(zip(residues_info, sasa))
    surf_charge_dict = dict(zip(residues_info, surf_charge))
    surf_hydroph_dict = dict(zip(residues_info, surf_hydroph))
    
    print('# SASA surface surf_charge surf_hydrophobicity')
    for i,s in enumerate(sasa):
        print("{:.4f} {:.4f} {:.2f} {:.4f}".format(s, surf[i], surf_charge[i], surf_hydroph[i]))

    sasaf = osp.join(output, "sasa.pdb")
    surf_chargef = osp.join(output, "surf_charge.pdb")
    surf_hydrophf = osp.join(output, "surf_hydroph.pdb")

    with open(topf, 'r') as rf, open(sasaf, 'w') as sf, open(surf_chargef, 'w') as scf, open(surf_hydrophf, 'w') as shf:
        for line in rf:
            if line.startswith("ATOM") and line[17:20] in codon.keys():
                chain = line[21]
                resn = line[17:20]
                resi = line[22:26].strip()
                info = chain+resn+resi
                
                sf.write(_replace_bfactor(line, sasa_dict[info]))
                scf.write(_replace_bfactor(line, surf_charge_dict[info]))
                shf.write(_replace_bfactor(line, surf_hydroph_dict[info]))                
                

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-o', '--output', type=str, default='output/', help='Output, string. A directory for save output.[default: output]')
    parser.add_argument('--stride', type=int, default=None, help="Only read every stride-th frame. [default: None]")
    parser.add_argument('--start', type=int, default=None, help="First frame to analyze. [default: None]")
    parser.add_argument('--end', type=int, default=None, help="Last frame to analyze. [default: None]")

    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
        
    main(topf=args.topf, trajf=args.trajf, start=args.start, end=args.end, stride=args.stride, output=args.output)
