from copy import deepcopy
from operator import ne
import os
import re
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
    

def atoms_pairs(traj, nbforce=None, smol='', smol_cutoff=0.3):
    """
    create positive and negative pairs
    """
    def select_str(values, itype='or', name='name'):
        return f" {name} " + f" {itype} {name} ".join(values)
    
    def _update(atoms: dict, atom: str, xyz: np.array):
        if atom in atoms:
            atoms[atom] = np.append(atoms[atom], xyz, axis=0)
        else:
            atoms[atom] = xyz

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

                        if charge > smol_cutoff:
                            _update(positive_dict, atom_str, atom_xyz)
                        elif charge < -smol_cutoff:
                            _update(negative_dict, atom_str, atom_xyz)

            if residue.name in ['LYS', 'ARG']:
                if residue.name == 'LYS':
                    atom_sel = select_str(["NZ", "HZ1", "HZ2", "HZ3"])
                    positive_atom = chain + ',' + str(residue) + ',NH3'
                else:
                    atom_sel = select_str(['CZ', 'NH1', 'HH11', 'HH12', 'NH2', 'HH21', 'HH22'])
                    positive_atom = chain + ',' + str(residue) + ',C-NH2-NH2'
                mass = mdtraj.compute_center_of_mass(traj, select=(f'(resid {residue.index}) and ({atom_sel})'))
                # traj = create_topology(traj, mass, 'NH3', residue)
                
                _update(positive_dict, positive_atom, mass)
            
            elif residue.name in nega_residues:
                for atom in residue.atoms:
                    if atom.name in nega_atoms:
                        negative_atom = chain + ',' + str(atom)
                        _update(negative_dict, negative_atom, traj.xyz[:, atom.index])

    positive_dict = dict()
    negative_dict = dict()

    nega_residues = ['ASP', 'GLU', 'SER', 'TYR']
    nega_atoms = ['OD1', 'OD2', 'OE1', 'OE2', 'OG', 'OH']

    if isinstance(traj, Iterable):
        for t in traj:
            get_pairs(t)
    else:
        get_pairs(traj)
    
    # print(f'DEBUG xyz == {traj.xyz[:,0]}')
    return positive_dict, negative_dict


def distance_pairs(positive_dict, negative_dict, distance_cutoff=0.5, freq=0, charge_cutoff=0.5):
    
    def _distance(axyz, bxyz):
        return np.linalg.norm(axyz - bxyz, axis=-1)

    result = {}
    for p_atom, p_xyz in positive_dict.items():
        if 'SMOL' in p_atom and float(p_atom.split(',')[-1]) < charge_cutoff:
            continue

        for ne_atom, ne_xyz in negative_dict.items():
            
            # select smol based on charge_cutoff
            if 'SMOL' in ne_atom and float(ne_atom.split(',')[-1]) > -charge_cutoff:
                continue
            
            # remove same chain
            if p_atom.split(',')[0] == ne_atom.split(',')[0]:
                continue

            distances = _distance(p_xyz, ne_xyz)
            dis_presence = np.logical_and(0 < distances, distances < distance_cutoff)
            mask = np.mean(dis_presence, axis=0) > freq

            if not mask:
                continue
            else:
                res_distances = distances * dis_presence
                mres_distances = np.true_divide(res_distances.sum(0), (res_distances != 0).sum(0))
                
                mpresence = np.mean(dis_presence)

                result[(p_atom, ne_atom)] = mres_distances, mpresence, p_xyz, ne_xyz

    all_dict = deepcopy(positive_dict)
    all_dict.update(negative_dict)

    result_cp = deepcopy(result)
    for atom, axyz in all_dict.items():
        for pair, (mres_distances, mpresence, p_xyz, ne_xyz) in result.items():
            if atom not in pair  and pair in result_cp \
                and _distance(axyz, p_xyz).mean() < mres_distances and _distance(axyz, ne_xyz).mean() < mres_distances:
                print(f'DEBUG: B_atom == {atom}   A_atom == {pair[0]}  C_atom == {pair[1]}')
                del result_cp[pair]

    return result_cp        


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

    nbforce = None

    traj = load_dcd(traj, top=gro if gro else top, nt=nt, is_protein=is_protein)

    if smol:
        if gro:
            mmtop=GromacsTopFile(top, includeDir=gmx_top_dir)
        else:
            mmtop = AmberPrmtopFile(top)

        mmsystem = mmtop.createSystem()
        # amber 3 / gromacs 0
        nbforce = mmsystem.getForce(0)
        # ToDo 
        # nf  = mmsystem.getNumForces()
        # for i in range(nf):
        #     t_force = mmsystem.getForce(i)
        #     name = t_force.getName()
        #     if name == 'NonbondedForce':
        #         nbforce = t_force

    print('step1. find charge that meet the criteria.')
    pairs = atoms_pairs(traj, nbforce=nbforce, smol=smol, smol_cutoff=0.3)

    print('step2. find distances that meet the criteria.')
    # result = _compute_distance_presence(traj, pairs, distance_cutoff, freq)
    result = distance_pairs(*(pairs), distance_cutoff=distance_cutoff, freq=freq, charge_cutoff=charge_cutoff)
    # print('DEBUG: result === ', result)

    print('step4. print and save result.')
    title = 'Bridge1 -- Bridge2 --  Distances -- Presence'
    info_label=lambda r: f'{str(r[0][0])} -- {str(r[0][1])} -- {str(r[1][0])} -- {str(r[1][1])}'
    print_info(title, info_label, out_dpath, result, output=output)


if __name__ == '__main__':                                                              
                                                                 
    args = argument()
    distance_cutoff = args.dis

    # distance_cutoff = 0.5
    main(args.top, args.traj, gro=args.gro, nt=args.nt, out_dpath=args.od, distance_cutoff=distance_cutoff, charge_cutoff=args.char, freq=args.freq,
     gmx_top_dir=args.topd, output=args.o, smol=args.smol, is_protein=args.isprot)
