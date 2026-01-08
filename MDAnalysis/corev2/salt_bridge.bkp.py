import os
import sys
import subprocess as sp
import numpy as np
import itertools
import mdtraj
from collections.abc import Iterable
from openmm.app import AmberPrmtopFile, GromacsTopFile
# from MDAnalysis.core.load import load_dcd
from MDAnalysis.corev2.load import load_dcd
from MDAnalysis.tools.new_topology import fast_distance_pairs
from MDAnalysis.utils.util import print_info, argument


def clean_top(top, inp_type, out_dpath):
    """
    find include charge info from top and save.
    """
    clean_name = f'{inp_type}_clean.info'
    clean_file = os.path.join(out_dpath, clean_name) 
    if inp_type == 'gromacs':
        cmd=f"sed -n '/\[ atoms ]/,/\[ /{{//!p}}' {top} | grep -v '^;' > {clean_file}"   
    else:
        cmd = f"sed -n '/%FLAG CHARGE/,/%FLAG ATOMIC_NUMBER/{{//!p}}' {top} | grep -v '^%' > {clean_file}"

    if not os.path.exists(clean_file):
        sp.Popen(cmd,shell=True).communicate()

    return clean_file
    

def atoms_pairs(traj, mmsystem=None, smol='', smol_cutoff=0.3):
    """
    create positive and negative pairs
    """
    def select_str(values, itype='or', name='name'):
        return f" {name} " + f" {itype} {name} ".join(values)
    
    def _append(atoms, atom, xyzs, xyz):
        if atom in atoms:
            _index = atoms.index(atom)
            xyzs[_index] = np.append(xyzs[_index], xyz, axis=0)
        else:
            atoms.append(atom)
            xyzs.append(xyz)

    def get_pairs(traj):
        for residue in traj.topology.residues:

            chain = str(residue.chain.index)
            
            if smol and residue.name in smol.upper().split(','):
                for atom in residue.atoms:
                    if not str(atom.name).startswith('C'): 
                        charge, sigma, epsilon = nbforce.getParticleParameters(atom.index)
                        charge = charge._value
                        # TODO TEST ！！
                        # charge = -0.6

                        print(f'[INFO]: smol  ==  {str(atom), atom.index}  charge == {charge}', )
                        atom_str = 'SMOL'+ chain + ',' + str(atom) + ',' + str(charge)
                        atom_xyz = traj.xyz[:, atom.index]

                        if charge > smol_cutoff or charge < -smol_cutoff:
                            _append(positive_atoms, atom_str, positive_xyzs, atom_xyz)
                        # elif charge < -charge_cutoff:
                            _append(negative_atoms, atom_str, negative_xyzs, atom_xyz)

            if residue.name in ['LYS', 'ARG']:
                if residue.name == 'LYS':
                    atom_sel = select_str(["NZ", "HZ1", "HZ2", "HZ3"])
                    positive_atom = chain + ',' + str(residue) + ',NH3'
                else:
                    atom_sel = select_str(['CZ', 'NH1', 'HH11', 'HH12', 'NH2', 'HH21', 'HH22'])
                    positive_atom = chain + ',' + str(residue) + ',C-NH2-NH2'
                mass = mdtraj.compute_center_of_mass(traj, select=(f'(resid {residue.index}) and ({atom_sel})'))
                # traj = create_topology(traj, mass, 'NH3', residue)
                
                _append(positive_atoms, positive_atom, positive_xyzs, mass)
            
            elif residue.name in nega_residues:
                for atom in residue.atoms:
                    if atom.name in nega_atoms:
                        negative_atom = chain + ',' + str(atom)
                        _append(negative_atoms, negative_atom, negative_xyzs, traj.xyz[:, atom.index])

    if smol:
        nbforce = mmsystem.getForce(0)

    positive_atoms = []
    negative_atoms = []

    positive_xyzs = []
    negative_xyzs = []

    nega_residues = ['ASP', 'GLU', 'SER', 'TYR']
    nega_atoms = ['OD1', 'OD2', 'OE1', 'OE2', 'OG', 'OH']

    if isinstance(traj, Iterable):
        for t in traj:
            get_pairs(t)
    else:
        get_pairs(traj)
    
    # print('DEBUG: positive_atoms', positive_atoms)
    # print('DEBUG: negative_atoms', negative_atoms)
    atoms = np.array(list(itertools.product(positive_atoms, negative_atoms)))
    xyzs = np.array(list(itertools.product(positive_xyzs, negative_xyzs)))
    return atoms, xyzs


def distance_presence(pairs, distance_cutoff=0.5, freq=0):
    
    atoms_pairs = pairs[0]
    xyz_pairs = pairs[1]

    distances = fast_distance_pairs(xyz_pairs)

    # dis_presence = 0 < distances < distance_cutoff 
    dis_presence = np.logical_and(0 < distances, distances < distance_cutoff)
    # charge_presence = (pairs[1][:,0] * pairs[1][:,1]) < 0

    # presence = np.logical_and(dis_presence, charge_presence)
    presence = dis_presence

    mask = np.mean(presence, axis=0) > freq
       
    res_distances = (distances * presence).compress(mask, axis=1)
    mres_distances = np.true_divide(res_distances.sum(0), (res_distances != 0).sum(0))

    res_atom_pairs = atoms_pairs.compress(mask, axis=0)
    # res_charge_pairs = pairs[1].compress(mask, axis=0)

    mpresence = np.mean(presence.compress(mask, axis=1), axis=0)

    return res_atom_pairs, mres_distances, mpresence
  

def shortest_pairs(result, charge_cutoff=0.5, smol=''):
    def _remove_smol(atom1, atom2, dis):
        for smol_pair in smol_dict.keys():
            if (atom1 and atom2) in smol_pair and dis > smol_dict[smol_pair]: 
                return True

    smol_dict = {i[0][0] + i[0][1]: i[1] for i in zip(*result) if 'SMOL' in i[0][0] and 'SMOL' in i[0][1]}
    # remove same chain and get shortest distances for each atom pairs
    short_dis = lambda index, result: {d[0][index]:d for d in sorted(result, key=lambda x: x[1], reverse=True) if d[0][0] != d[0][1]}.values()
    short = short_dis(0, zip(*result))
    short = list(short_dis(1,short))
    result2 = []

    for i in short:
        # print(f'DEBUG: i == {i}')
        atom1 = i[0][0]
        atom2 = i[0][1]
        dis = i[1]
        if atom1.split(',')[0] != atom2.split(',')[0]:
            if 'SMOL' in atom1 + atom2:
                if _remove_smol(atom1, atom2, dis):
                    continue

                if 'SMOL' in atom1:
                    atom1_charge = float(atom1.split(',')[-1])
                    print(f'DEBUG: atom1_charge == {atom1_charge}')
                    if atom1_charge >= charge_cutoff:
                        result2.append(i)
                else:
                    atom2_charge = float(atom2.split(',')[-1])
                    print(f'DEBUG: atom2_charge == {atom2_charge}')
                    if atom2_charge <= -charge_cutoff:
                        result2.append(i)
            else:
                result2.append(i)

    # result = [i for i in short if i[0][0][0] != i[0][1][0]]
    result2.sort(key=lambda x: x[0][0])
    return result2

def main(top, traj,  gro='', nt=10,  is_protein=True, gmx_top_dir=None, output='bridge.info',
        out_dpath='output', distance_cutoff=0.5, charge_cutoff=0.5, freq=0, smol=''):
    """
    Identify salt bridge based on cutoffs.
    ----------
    Params
    top (str, required): Pass in either the path to a topology, amber is .prmtop. gromacs is .top .
    traj (str, required): Filename or list of filenames containing trajectory files of a single format.
    gro (str, optional): The path to .gro file for gromacs.
    inp_type (str, optional): Gromacs or amber. Defaults to 'gromacs'.
    gmx_top_dir (str, optional): string=None. If inp_type is gromacs, we would need to include it. 
                                A directory in which to look for other files included from the
                                top file. If not specified, we will attempt to locate a gromacs
                                installation on your system. When gromacs is installed in
                                /usr/local, this will resolve to /usr/local/gromacs/share/gromacs/top
    out_dpath (str, optional): Output directory. Defaults to 'output/'.
    output(str, optional): Output name. Defaults to 'bridge.info'.
    distance_cutoff (float, optional):  Distance cutoff in nanometers, default=0.5 .
    charge_cutoff (float, optional): Charge  cutoff, default=0.5 .
    freq (float, optional):  default=0. Return only salt bridge that occur in greater this fraction of the
    frames in the trajectory. 

    ----------
    Returns
    A file, information include the atom pairs of formed salt bridg, atom pairs distances and probability.
    
    """

    os.makedirs(out_dpath, exist_ok=True)
    out_dpath = os.path.abspath(out_dpath)

    mmsystem = None

    traj = load_dcd(traj, top=gro if gro else top, nt=nt, is_protein=is_protein)

    if smol:
        if gro:
            mmtop=GromacsTopFile(top, includeDir=gmx_top_dir)
        else:
            mmtop = AmberPrmtopFile(top)

        mmsystem = mmtop.createSystem()

    print('step1. find charge that meet the criteria.')
    pairs = atoms_pairs(traj, mmsystem=mmsystem, smol=smol, smol_cutoff=0.5)

    print('step2. find distances that meet the criteria.')
    # result = _compute_distance_presence(traj, pairs, distance_cutoff, freq)
    result = distance_presence(pairs, distance_cutoff, freq)
    # print('DEBUG: result === ', result)

    print('step3. get shortest distances for each atom pairs.')
    result = shortest_pairs(result, charge_cutoff=charge_cutoff, smol=smol)
    # print('DEBUG: result2 === ', result)

    print('step4. print and save result.')
    title = 'Bridge1 -- Bridge2 --  Distances -- Presence'
    info_label=lambda r: f'{str(r[0][0])} -- {str(r[0][1])} -- {str(r[1])} -- {str(r[2])}'
    print_info(title, info_label, out_dpath, result, output=output)


if __name__ == '__main__':                                                              
                                                                 
    args = argument()
    distance_cutoff = args.dis

    # distance_cutoff = 0.5
    main(args.top, args.traj, gro=args.gro, nt=args.nt, out_dpath=args.od, distance_cutoff=distance_cutoff, charge_cutoff=args.char, freq=args.freq,
     gmx_top_dir=args.topd, output=args.o, smol=args.smol, is_protein=args.isprot)
