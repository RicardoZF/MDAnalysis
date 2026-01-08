import numpy as np
import pandas as pd


all_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'SER',
               'THR', 'CYS', 'MET', 'ASN', 'GLN', 'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'OTH']
saltbridge_residues = [['ARG', 'LYS'], ['ASP', 'GLU']]
stacking_residues = ['PHE', 'TYR', 'TRP', 'HIS']
cation_residues = ['ARG', 'LYS', 'HIS']
hydrophobic_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP',  'CYS', 'MET']

def compute_distance(xyz, pairs):
    "Distance between pairs of points in each frame"
    delta = np.diff(xyz[:, pairs], axis=2)[:, :, 0]
    return (delta ** 2.).sum(-1) ** 0.5

def fast_distance_pairs(xyz_pairs):
    """
    
    Returns
    -------
    distances : np.ndarray, shape=(n_frames, num_pairs), dtype=float
        The distance, in each frame, between each pair of atoms.
    """
    return np.array([np.linalg.norm(xyz_pair[0] - xyz_pair[1], axis=-1) for xyz_pair in xyz_pairs]).T

def get_charge(index, nbforce, charge_cutoff=0):
    """Use openMM get atom charge.  
    
    example:
    >>> mmtop = AmberPrmtopFile(top)
    >>> system = mmtop.createSystem()
    >>> nbforce = system.getForce(0)
    >>> charge = get_charge(atom_index, nbforce, charge_cutoff = 0.2)
    >>> charge 
        if > 0.2 or < -0.2, return charge else return 0 
    """
    charge, sigma, epsilon = nbforce.getParticleParameters(index)
    charge = charge._value
    if charge > charge_cutoff or charge < -charge_cutoff:
        return charge 
    else:
        return 0
