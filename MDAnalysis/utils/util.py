import argparse
import sys
import pandas as pd
import os


def argument():
    parser = argparse.ArgumentParser()
    parser.add_argument('-tobj', type=str, help='Input, string. An pickle filename containing md.Trajectory object.')
    parser.add_argument('-traj', type=str, help='Input, string. Trajectory file.')
    parser.add_argument('-top', type=str, help='Input, string. Topology file.')
    parser.add_argument('-topd', type=str, help='Input, string. If inp_type is gromacs, we would need to include it.\n'
                                                'A directory in which to look for other files included from the top file\n')
    parser.add_argument('-gro', type=str, default='', help='Input, string. The path to .gro file for gromacs.\n'
                                                           'default=""')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output\n'
                                                                 'default output/')
    parser.add_argument('-nt', type=int, default=10, help='Int, default=10. Only read every stride-th frame.')
    parser.add_argument('-isprot', type=int, default=1, help='int, default is 1. Select topology for not water and not Cl- and not Na+.')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png. Default 1000.')                                                                                                   
    parser.add_argument('--dpt', type=int, default=100, help='Int, default=100. Data point nums.')
    parser.add_argument('-dis', type=float, default=0.35, help='Input, float. Distance_cutoff.\n'
                                                                'default is 0.35')         
    parser.add_argument('-char', type=float, default=0.5, help='Input, float. Charge cutoff\n'
                                                                'default is 0.5')
    parser.add_argument('-freq', type=float, default=0, help='Input, float.Return only salt bridge that occur in greater this fraction of the frames in the trajectory.\n'
                                                                'default is 0')
    parser.add_argument('-smol', type=str, default='', help="Input,string. Small molecules that need to be analyzed, split with , eg. sm1,sm2 . \n"
                                                           "Default is \"\"")                                                         
    parser.add_argument('-o', type=str, default='bridge.info', help='Output, string. Output file name.\n'
                                                                    'default bridge.info')
    parser.add_argument('--index0', type=int, default=1, help='Int. Option, Output residue index start with index0.\n'
                                                              'Default 1.')
    parser.add_argument('-res', type=str, default='', help="Input,string. Range residues queries for dssp, split by ',' .\n"
                                                            "Default is \"\"")
    parser.add_argument('-ai', type=str, nargs="+", help='Input, string. The atom indices for '
                                                         'compute angles-need 3 atom'
                                                         'or compute dihedral_angles-need 4 atom')
    parser.add_argument('-a', type=str, default='angle1',
                        help='Input, string. Select compute angles or dihedral_angles.'
                             'option angle1(angles) or angle2(dihedral_angles)\n'
                             'Default is angle1')
    args = parser.parse_args()

    if len(sys.argv) < 3:
        parser.print_help()
    
    os.makedirs(args.od, exist_ok=True)
    
    return args


def nptocsv(csv_data, csv_path, header, index=False, sep='\t'):
    pd.DataFrame(csv_data).to_csv(csv_path, header=header, index=index, sep=sep)


def print_info(title, info_label, out_dpath, result, output='bridge.info'):

    if isinstance(result, dict):
        result = result.items()

    with open(os.path.join(out_dpath, output), 'w') as f:
        i = True
        for r in result:
            if i:
                title = title
                print(title)
                f.write(title+'\n')
                i = False
            info = info_label(r)
            if info:
                print(info)
                f.write(info+'\n')
