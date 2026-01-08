#!/usr/bin/env /data_test/lzzheng/apps/zydock/python_env/sfct/bin/python3.6 
import mdtraj 
import os, sys
import numpy as np 
import pandas as pd
import datetime 


def fast_distance_pairs(coords_pro, coords_lig):
    return np.array([np.linalg.norm(coord_pro - coords_lig, axis=-1) for coord_pro in coords_pro])


all_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'SER',
               'THR', 'CYS', 'MET', 'ASN', 'GLN', 'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'OTH']
saltbridge_residues = [['ARG', 'LYS', 'HIS'], ['ASP', 'GLU']]
stacking_residues = ['PHE', 'TYR', 'TRP', 'HIS']
cation_residues = ['ARG', 'LYS', 'HIS']
hydrophobic_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'CYS', 'MET']


class PdbqtParser(object):

    """Parse PDBQT file.
    Parameters
    ----------
    pdbqt_fn : str, or list
        Input pdbqt file. Or the line contents of the pdbqt file.
    Examples
    --------
    >>> pdbqt = PdbqtParser("pdb.pdbqt")
    >>> df = pdbqt.to_dataframe()
    >>> df.values
    >>> df.columns
    >>> df['serial']
    """

    def __init__(self, pdbqt_fn=None):
        self.fn = pdbqt_fn
        self.df = None
        self.coordinates_ = None
        self.rec_ele = None

    def _get_atom_lines(self):
        if isinstance(self.fn, list) and len(self.fn):
            return [x for x in self.fn if len(x.split()) > 5 and x.split()[0] == "ATOM"]

        if not os.path.exists(self.fn):
            print("INFO: No such pdbqt {}".format(self.fn))
            return []

        with open(self.fn) as lines:
            #lines = [x for x in lines if len(x.split()) > 5 and x[21] == "A"]
            lines = [x for x in lines if len(x.split()) > 5 and x.split()[0] == "ATOM"]
        return lines

    def _element_determinator(self, element, atomname):

        if len(element) == 1:
            if element == "A":
                return "C"
            elif element.upper() not in ['C', 'H', 'N', 'O', 'P', 'S', 'K', 'I', 'F']:
                print("INFO: find unusal element ", element, "and it will be replace by %s" % atomname[0].upper())
                return atomname[0].upper()
            else:
                return element.upper()
        elif len(element) == 2:
            e = element.upper()
            if e in ['BR', 'CL', 'MG', 'ZN']:
                return e
            else:
                return e[0]
        else:
            return "NA"

    def _residue_name_fix(self, resname):

        if resname in all_residues:
            return resname
        elif resname in ['HIE', 'HID', 'HIP']:
            return "HIS"
        elif resname in ['MES', 'MER', ]:
            return "MET"
        elif resname in ['CYX', 'CXS',]:
            return "CYS"
        else:
            print("warning: strange resname {}".format(resname))
            return "OTH"

    def _parse_atom_line(self, line):
        try:
            _atom_id = int(line[6:11].strip())
        except:
            _atom_id = 0
            print("Warning: ", line)
        _atom_name = line[12:16].strip()
        _chainid = line[21]
        _res_name = self._residue_name_fix(line[17:20].strip())

        try:
            _res_id = int(line[22:26].strip())
        except ValueError:
            _res_id = 0
            print("warning: strange resid ")
            print(line)
            _res_id = -1
            #return None
        # coordination in unit: angstrom

        try:
            _x = float(line[30:38].strip())
            _y = float(line[38:46].strip())
            _z = float(line[46:54].strip())
        except:
            print("warning: strange pdbqt line")
            print(line)
            _x = float(line.split()[5])
            _y = float(line.split()[6])
            _z = float(line.split()[7])

            print(_x, _y, _z)

        _element = line[13]

        #_element = self._element_determinator(line[76:79].strip(), _atom_name)
        try:
            _charge = float(line[70:76].strip())
        except ValueError:
            _charge = 0.0

        _resid = "{}-{}-{}".format(_res_name, _chainid, _res_id)

        return [_atom_id, _atom_name, _chainid, _res_name,
                _res_id, _x, _y, _z, _element, _charge, _resid]

    def to_dataframe(self, chainID=None):
        atom_lines = self._get_atom_lines()
        if atom_lines is None or len(atom_lines) == 0:
            return None
        else:
            _data = []
            for line in atom_lines:
                _items = self._parse_atom_line(line)
                if _items is not None:
                    _data.append(_items)
                else:
                    pass

            _df = pd.DataFrame(_data, columns=['serial', 'name', 'chain', 'resName',
                                               'resSeq', 'x', 'y', 'z', 'element', 'charge', 'res-id'])

            self.df = _df.copy()
            self.coordinates_ = _df[['x', 'y', 'z']].values

            if chainID is not None:
                self.df = self.df[self.df['chain'] == chainID]

            return self.df

    def parse_pdbqt(self, chainID=None, noHydrogen=True):
        if self.df is None:
            self.to_dataframe(chainID=chainID)

        if noHydrogen:
            self.df = self.df[self.df['element'] != 'H']

        return self.df


class InteractType(object):

    def __init__(self, df1, df2):
        self.df1, self.df2 = df1, df2 

        self.xyz1 = self.df1[['x', 'y', 'z']].values 
        self.xyz2 = self.df2[['x', 'y', 'z']].values 

        self.mindist_cutoff = 6.0
        self.is_interaction = False 
        self._min_distance()

        self.sidechain_A = self.df1[~self.df1['name'].isin(['N', 'C', 'CA', 'O'])][['x', 'y', 'z']].values
        self.sidechain_B = self.df2[~self.df2['name'].isin(['N', 'C', 'CA', 'O'])][['x', 'y', 'z']].values
        try:
            self.side_chain_mindist = np.min(fast_distance_pairs(self.sidechain_A, self.sidechain_B))
        except: 
            self.side_chain_mindist = 99.99

        self.resname_A = self.df1['resName'].values[0]
        self.resname_B = self.df2['resName'].values[0]
        self.resid_A = self.df1['res-id'].values[0]
        self.resid_B = self.df2['res-id'].values[0]

        self.is_salt_bridge_ = False
        self.saltbridge_residues = saltbridge_residues
        self.stacking_residues = stacking_residues

    def _min_distance(self):
        min_dist = np.min(fast_distance_pairs(self.xyz1, self.xyz2))
        if min_dist > self.mindist_cutoff:
            self.is_interaction = False 
        else:
            self.is_interaction = True  

        return self 

    def is_hdyrogen_bond(self):
        #print("hydrogen bond ", self.resname_A, self.resname_B)
        if not self.is_salt_bridge_:
            atoms1 = self.df1[self.df1['element'].isin(['N', 'O'])][['x', 'y', 'z']].values
            atoms2 = self.df2[self.df2['element'].isin(['N', 'O'])][['x', 'y', 'z']].values

            min_dist = np.min(fast_distance_pairs(atoms1, atoms2))
            if min_dist < 4.0:
                reprot_line = "{:12s} {:12s} Hydrogen-Bond".format(self.resid_A, self.resid_B)
                print("{:12s} {:12s} Hydrogen-Bond".format(self.resid_A, self.resid_B))
                return True, reprot_line
        
        return False, ""
    
    def is_salt_bridge(self):
        if self.is_interaction:
            self.is_salt_bridge_ = False 
            if (self.resname_A in self.saltbridge_residues[0] and self.resname_B in self.saltbridge_residues[1]) or \
                (self.resname_A in self.saltbridge_residues[1] and self.resname_B in self.saltbridge_residues[0]):
                #print("salt-bridge min dist", self.side_chain_mindist)
                if self.side_chain_mindist < 4.0:
                    report_line = "{:12s} {:12s} Salt-Bridge".format(self.resid_A, self.resid_B)
                    print("{:12s} {:12s} Salt-Bridge".format(self.resid_A, self.resid_B))
                    self.is_salt_bridge_ = True  
                    return True, report_line

        return False, ""

    def is_pi_stacking(self):
        if self.is_interaction:
            if self.resname_A in stacking_residues and self.resname_B in stacking_residues:
                if self.side_chain_mindist < 4.5:
                    report_line = "{:12s} {:12s} Pi-Pi-Stacking".format(self.resid_A, self.resid_B)
                    print("{:12s} {:12s} Pi-Pi-Stacking".format(self.resid_A, self.resid_B))
                    return True, report_line

        return False, ""

    def is_cation_pi(self):
        if self.is_interaction:
            if (self.resname_A in cation_residues and self.resname_B in stacking_residues) or \
                (self.resname_B in cation_residues and self.resname_A in stacking_residues) :
                if self.side_chain_mindist < 4.0:
                    print("{:12s} {:12s} Cation-Pi-Stacking".format(self.resid_A, self.resid_B))
                    report_line = "{:12s} {:12s} Cation-Pi-Stacking".format(self.resid_A, self.resid_B)
                    return True, report_line

        return False, ""

    def is_hydrophobic_interaction(self):
        if self.is_interaction:
            if self.resname_A in hydrophobic_residues and self.resname_B in hydrophobic_residues:
                if self.side_chain_mindist < 4.0:
                    print("{:12s} {:12s} Hydrophobic-Interaction".format(self.resid_A, self.resid_B))
                    reprot_line = "{:12s} {:12s} Hydrophobic-Interaction".format(self.resid_A, self.resid_B)
                    return True, reprot_line 

        return False, ""


def report_interactions(inp):

    pdb1 = PdbqtParser(inp)
    dfA = pdb1.parse_pdbqt(chainID="A")

    pdb2 = PdbqtParser(inp)
    dfB = pdb2.parse_pdbqt(chainID="B")

    resid_A = dfA['res-id'].unique()
    resid_B = dfB['res-id'].unique()
    #print("[INFO]{}: pdb processed".format(datetime.datetime.now()))

    xyz1 = dfA[dfA['name'] == 'CA'][['x', 'y', 'z']].values
    xyz2 = dfB[dfB['name'] == 'CA'][['x', 'y', 'z']].values
    dist_mtx = fast_distance_pairs(xyz1, xyz2)
    pairs = []
    report_lines = []
    for i in range(xyz1.shape[0]):
        for j in range(xyz2.shape[0]):
            if dist_mtx[i][j] < 15.0:
                pairs.append((resid_A[i], resid_B[j]))
   
    for (rA, rB) in pairs:
        df1 = dfA[dfA['res-id'] == rA]
        df2 = dfB[dfB['res-id'] == rB]
        intertype = InteractType(df1, df2)
        #print("residueA and B", rA, rB) 
        if not intertype.is_interaction:
            continue

        for _type in [intertype.is_salt_bridge, intertype.is_cation_pi, intertype.is_pi_stacking, intertype.is_hydrophobic_interaction, intertype.is_hdyrogen_bond]:
            condition, out_line = _type()
            if condition:
                report_lines.append(out_line)  
                break
                 
    return report_lines


if __name__ == "__main__":

    lines = report_interactions(sys.argv[1])
    with open(sys.argv[2], "w") as tf:
        for l in lines:
            tf.write(l + "\n")
    tf.close()