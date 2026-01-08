import os



all_residues = ['GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'PHE', 'TYR', 'TRP', 'SER',
               'THR', 'CYS', 'MET', 'ASN', 'GLN', 'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'OTH']


class PdbParser(object):

    """Parse pdb file.
    Parameters
    ----------
    pdb_fn : str, or list
        Input pdb file. Or the line contents of the pdb file.
    Examples
    --------
    >>> pdb = PdbParser("pdb.pdb")
    >>> df = pdb.to_dataframe()
    >>> df.values
    >>> df.columns
    >>> df['serial']
    """

    def __init__(self, pdb_fn=None, protein=True, resnames=None):
        self.fn = pdb_fn
        self.df = None
        self.coordinates_ = None
        self.rec_ele = None
        self.protein = protein
        self.resnames = resnames

    def _get_lines(self):
        line_types = ["ATOM"] if self.protein else ["ATOM", "HETATM"]

        if isinstance(self.fn, list) and len(self.fn):
            return [x for x in self.fn if len(x.split()) > 5 and x[:6].strip() in line_types]

        if not os.path.exists(self.fn):
            print("INFO: No such pdb {}".format(self.fn))
            return []

        with open(self.fn) as lines:
            lines = [x for x in lines if len(x.split()) > 5 and x[:6].strip() in line_types]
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
        _chainid = line[21] if line[21] else 'NAN'
        _res_name = line[17:20].strip()
        # if self.protein:
        #     _res_name = self._residue_name_fix()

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
            print("warning: strange pdb line")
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

    def print_chain_res(self):
        resid = ''
        chain_id = ''
        res0 = -1
        cha0 = -1

        result = {}
        lines = self._get_lines()
        for line in lines:
            parse_atoms = self._parse_atom_line(line)
            if chain_id != parse_atoms[2]:
                chain_id = parse_atoms[2]
                cha0 += 1
            if resid != parse_atoms[4]:
                resid = parse_atoms[4]
                res0 += 1
            
            rkey = (chain_id, cha0)
            if rkey not in result:
                result[rkey] = [[res0], [resid]]
            else:
                rval = result[rkey]
                if len(rval[0]) < 2:
                    rval[0].append(res0)
                    rval[1].append(resid)
                else:
                    rval[0][1] = res0
                    rval[1][1] = resid
        
        for k,v in result.items():
            print(f'chain {k[0]} {k[1]} {v[0][0]}-{v[0][1]} {v[1][0]}-{v[1][1]} {v[0][1] - v[0][0] + 1}')
            
        return result