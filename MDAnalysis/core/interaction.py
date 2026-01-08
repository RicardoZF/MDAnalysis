#!/usr/bin/env python
import mdtraj 
import os, sys
import numpy as np 
import itertools
import argparse

all_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'SER',
               'THR', 'CYS', 'MET', 'ASN', 'GLN', 'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'OTH']
saltbridge_residues = [['ARG', 'LYS', 'HIS'], ['ASP', 'GLU']]
stacking_residues = ['PHE', 'TYR', 'TRP', 'HIS']
cation_residues = ['ARG', 'LYS', 'HIS']
hydrophobic_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'CYS', 'MET']


class InteractType(object):

    def __init__(self, traj, resi1, resi2, mindist_cutoff=0.6, freq=0, hbond_cutoff=0.4):
        
        self.traj = traj
        self.res1 = traj.top.residue(resi1)
        self.res2 = traj.top.residue(resi2)
        self.hbond_cutoff = hbond_cutoff
        self.freq = freq
        
        min_dist = np.min(mdtraj.compute_contacts(self.traj, contacts=[(self.res1.index, self.res2.index)], 
                                                  scheme="closest")[0])
        
        self.is_interaction = True if min_dist <= mindist_cutoff else False
        
        self.resname_A = self.res1.name
        self.resname_B = self.res2.name

        self.is_salt_bridge_ = False
        self.saltbridge_residues = saltbridge_residues
        self.stacking_residues = stacking_residues

    def side_chain_freq(self, dist_cutoff=0.4):
        _dist = mdtraj.compute_contacts(self.traj, contacts=[(self.res1.index, self.res2.index)], scheme="sidechain")[0]
        freq = np.where(_dist < dist_cutoff, 1, 0).mean()
        return freq
        
    def is_hdyrogen_bond(self):
        #print("hydrogen bond ", self.resname_A, self.resname_B)
        if not self.is_salt_bridge_:
            _find_atoms = lambda r: [a.index for a in r.atoms if a.element.symbol in ['N', 'O']]
            atoms1 = _find_atoms(self.res1) 
            atoms2 = _find_atoms(self.res2) 
            atom_pairs = list(itertools.product(atoms1, atoms2))
            _dist = mdtraj.compute_distances(self.traj, atom_pairs=atom_pairs)
            mean_freqs = np.where(_dist < self.hbond_cutoff, 1, 0).mean(axis=0)
            
            for ndx, mean_freq in enumerate(mean_freqs):
                if mean_freq > self.freq:
                    atom1 = [a for a in self.res1.atoms if a.index == atom_pairs[ndx][0]][0]
                    atom2 = [a for a in self.res2.atoms if a.index == atom_pairs[ndx][1]][0]
                    reprot_line = "{:12s} {:12s} {:12s} Hydrogen-Bond".format(str(atom1), str(atom2), str(mean_freq))
                    print(reprot_line)
                    return True, reprot_line
                
        return False, ""
    
    def is_salt_bridge(self):
        if self.is_interaction:
            self.is_salt_bridge_ = False 
            if (self.resname_A in self.saltbridge_residues[0] and self.resname_B in self.saltbridge_residues[1]) or \
                (self.resname_A in self.saltbridge_residues[1] and self.resname_B in self.saltbridge_residues[0]):
                #print("salt-bridge min dist", self.side_chain_mindist)
                freq = self.side_chain_freq(dist_cutoff=0.4)
                if freq > self.freq:
                    report_line = "{:12s} {:12s} {:12s} Salt-Bridge".format(str(self.res1), str(self.res2), str(freq))
                    print(report_line)
                    self.is_salt_bridge_ = True  
                    return True, report_line

        return False, ""

    def is_pi_stacking(self):
        if self.is_interaction:
            if self.resname_A in stacking_residues and self.resname_B in stacking_residues:
                # if self.side_chain_mindist < 4.5:
                freq = self.side_chain_freq(dist_cutoff=0.45)
                if freq > self.freq:
                    report_line = "{:12s} {:12s} {:12s} Pi-Pi-Stacking".format(str(self.res1), str(self.res2), str(freq))
                    print(report_line)
                    return True, report_line

        return False, ""

    def is_cation_pi(self):
        if self.is_interaction:
            if (self.resname_A in cation_residues and self.resname_B in stacking_residues) or \
                (self.resname_B in cation_residues and self.resname_A in stacking_residues) :
                freq = self.side_chain_freq(dist_cutoff=0.4)
                if freq > self.freq:
                    report_line = "{:12s} {:12s} {:12s} Cation-Pi-Stacking".format(str(self.res1), str(self.res2), str(freq))
                    print(report_line)

        return False, ""

    def is_hydrophobic_interaction(self):
        if self.is_interaction:
            if self.resname_A in hydrophobic_residues and self.resname_B in hydrophobic_residues:
                # if self.side_chain_mindist < 4.0:
                freq = self.side_chain_freq(dist_cutoff=0.4)
                if freq > self.freq:
                    report_line = "{:12s} {:12s} {:12s} Hydrophobic-Interaction".format(str(self.res1), str(self.res2), str(freq))
                    print(report_line)

        return False, ""


def report_interactions(topf: str, trajf: str=None, chain_ids: list=None, output='interaction.out'):
    
    print("load input ...")
    if trajf:
        traj = mdtraj.load(trajf, top=topf)
    else:
        traj = mdtraj.load(topf)
    
    if chain_ids:
        mdchains = [c for c in traj.top.chains if c.chain_id in chain_ids]
    else:
        mdchains = traj.top.chains
    
    print("make pairs ...")
   
    mdchain_pairs = list(itertools.combinations(mdchains, 2))
    
    all_resi_pairs = []
    for mdchain_pair in mdchain_pairs:
        all_resi1 = [r.index for r in mdchain_pair[0].residues]
        all_resi2 = [r.index for r in mdchain_pair[1].residues]
        all_resi_pairs.extend(list(itertools.product(all_resi1, all_resi2)))
       
    all_dist = mdtraj.compute_contacts(traj, contacts=all_resi_pairs, scheme="closest")[0]
    all_dist_min = np.min(all_dist, axis=0)
    filter_ndx = np.where(all_dist_min < 1.5)[0]
    
    res_pairs = np.array(all_resi_pairs)[filter_ndx]
    print("residue pairs lenth: ", len(res_pairs), "\n")
    
    print("find interaction ...")
    report_lines = []
    for resi1, resi2 in res_pairs:
        intertype = InteractType(traj, resi1, resi2)
        if not intertype.is_interaction:
            continue        
        for _type in [intertype.is_salt_bridge, intertype.is_cation_pi, intertype.is_pi_stacking, intertype.is_hydrophobic_interaction, intertype.is_hdyrogen_bond]:
            condition, out_line = _type()
            if condition:
                report_lines.append(out_line)  
                break
            
    with open(output, "w") as tf:   
        for l in report_lines:
            tf.write(l + "\n")
            
    return report_lines


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-t', '--trajf', type=str, help='Input, string. A trajectory file.')
    parser.add_argument('-p', '--topf', type=str, required=True, help='Input, string. A topology file.')
    parser.add_argument('-o', '--output', type=str, default='interaction.out', help='Output, string. A file for save output.[default: interaction.out]')
    parser.add_argument('-c', '--chain_ids', type=str, nargs='*', help="Calculate the interaction of the specified chains that chain_ids.")

    args = parser.parse_args()

    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit() 
        
    report_interactions(args.topf, trajf=args.trajf, chain_ids=args.chain_ids, output=args.output)