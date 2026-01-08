#!/usr/bin/env python
import os, sys
import os.path as osp
import argparse
import numpy as np
import matplotlib.pyplot as plt
import mdtraj
import json
import zipfile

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


def post_process(app_out, zip_list, zipf='jobout.zip'):
    # print("zip files ......")
    file_list = []
    with zipfile.ZipFile(zipf, 'w', zipfile.ZIP_DEFLATED) as f:
        for file in zip_list:
            if os.path.exists(file):
                arcname = file.replace(f'{app_out}/', '')  if f'{app_out}/' in file else osp.basename(file)
                file_list.append(arcname)
                f.write(file, arcname=arcname)
    return file_list


def main(topf, atom1, atom2, cutoff, trajf=None, start=None, end=None, stride=None, output='output', dpi=500, plot=False, do_zip=False):
    
    os.makedirs(output, exist_ok=True)


    if trajf:
        t = mdtraj.load(trajf, top=topf, stride=stride)
    else:
        t = mdtraj.load(topf)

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
            mdatom1 = chain_id+residue+atom_name 
            mdatom2 = chain_id+residue+atom_name 
            if mdatom == atom1:
                atom1_ndx = atom.index
            if mdatom == atom2:
                atom2_ndx = atom.index
    
    #print(atom1_ndx, atom2_ndx)

    if start:
        t = t[start-1:]
    
    if end:
        t = t[:end]

    if not (atom1_ndx or atom2_ndx):
        raise TypeError("{} or {} not in topology !!!".format(atom1, atom2))
    
    zip_list = []

    nac_distances = mdtraj.compute_distances(t, [(atom1_ndx, atom2_ndx)]) * 10
    nac_list = osp.join(output, "nac.list")
    np.savetxt(nac_list, nac_distances, fmt='%.4f',delimiter="\n")
    zip_list.append(nac_list)
    
    if plot: 
        plt.figure(figsize=(6, 6), dpi=500)
        plt.plot(nac_distances)
        nac_png = osp.join(output, "nac.png")
        plt.savefig(nac_png)
        zip_list.append(nac_png)
    
    nac_prob = np.where(nac_distances<cutoff)[0].size / nac_distances.size
    #print("Attack state probability: ", nac_prob)
    nac_probf = osp.join(output, "nac.prob")
    np.savetxt(nac_probf, [nac_prob], fmt='%.4f',delimiter="\n")
    zip_list.append(nac_probf)

    return nac_prob, nac_distances, zip_list
    
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-a1', '--atom1', type=str, required=True, help='Input, string. The one of two atoms of attacks state. \
                        It composed of chain id, residue name, residue id and atom name, such as "AGLU1CA". \
                        Also, it support atom index that start by 0.')
    parser.add_argument('-a2', '--atom2', type=str, required=True, help='Input, string. The other one of two atoms of attacks state,  in the same format as atom1')
    parser.add_argument('-c', '--cutoff', type=float, required=True, help='Input, float. Determine the cutoff distance for the attack state(Å).')
    parser.add_argument('-o', '--output', type=str, default='output/', help='Output, string. A directory for save output.[default: output]')
    parser.add_argument('--stride', type=int, default=None, help="Only read every stride-th frame. [default: None]")
    parser.add_argument('--start', type=int, default=None, help="First frame to analyze. [default: None]")
    parser.add_argument('--end', type=int, default=None, help="Last frame to analyze. [default: None]")
    parser.add_argument('--dpi', type=int, default=500, help='A dpi for png. [default: 500]')
    parser.add_argument('--plot', action='store_true', default=False, help='Save the picture of attacks state probability.[default: False]')
    parser.add_argument('--zip', action='store_true', dest='do_zip', default=False, help='Zip the result.[default: False]')
 
    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
    
    if not args.do_zip:
        main(topf=args.topf, trajf=args.trajf, atom1=args.atom1, atom2=args.atom2, cutoff=args.cutoff, 
                        start=args.start, end=args.end, stride=args.stride, output=args.output, dpi=args.dpi, plot=args.plot, do_zip=args.do_zip)
    else:
        try:
            nac_prob, nac_distances, zip_list = main(topf=args.topf, trajf=args.trajf, atom1=args.atom1, atom2=args.atom2, cutoff=args.cutoff, 
                   start=args.start, end=args.end, stride=args.stride, output=args.output, dpi=args.dpi, plot=args.plot, do_zip=args.do_zip)
            file_list = post_process(output, zip_list, zipf='jobout.zip')
            result = {'result': 'success', 'file_name': 'jobout.zip', 'file_size': osp.getsize('jobout.zip'), 'file_list': file_list, 'msg': ''}
        except Exception as e:
            result = {'result': 'failed', 'file_name': '', 'file_size': 0, 'file_list': [], 'msg': str(e)}
        
        with open('result.json', 'w') as f:
            json.dump(result, f)
