from dis import dis
from pickletools import read_uint1
import re
import sys
import os
import argparse
from openmm.app import AmberPrmtopFile, GromacsTopFile

from MDAnalysis.core.load import load_dcd
from MDAnalysis.tools.hbond import baker_hubbard

#from mdtraj import baker_hubbard


def main(top, traj, gro='', gmx_top_dir=None, out_dpath='output',  inp_type='gromacs', distance_cutoff: float=0.25, angle_cutoff: float=120, freq=0):
    """
    get hydrogen bonds and write the donor atom and the acceptor atom.
    
    The criterion employed is :math:`\\theta > 120` and
        :math:`r_\\text{H...Acceptor} < 2.5 A`.
    ----------
    Params
    top (str, required): Pass in either the path to a topology, amber is .prmtop. gromacs is .top .
    traj (str, required): Filename or list of filenames containing trajectory files of a single format.
    gro (str, optional): The path to .gro file for gromacs.
    #inp_type (str, optional): Gromacs or amber. Defaults to 'gromacs'.
    gmx_top_dir (str, optional): string=None. If inp_type is gromacs, we would need to include it. 
                                A directory in which to look for other files included from the
                                top file. If not specified, we will attempt to locate a gromacs
                                installation on your system. When gromacs is installed in
                                /usr/local, this will resolve to /usr/local/gromacs/share/gromacs/top
    out_dpath (str, optional): Output directory. Defaults to 'output/'.
    distance_cutoff (float, optional):  Distance cutoff in nanometers, default=0.35 .
    charge_cutoff (float, optional): Charge  cutoff, default=0.5 .
    freq (float, optional):  default=0. Return only salt bridge that occur in greater this fraction of the
    frames in the trajectory. 

    ----------
    Returns
    A file, information include the atom pairs of formed salt bridg, atom pairs distances and probability.
    
    """


    if gmx_top_dir:
        # openmm load gromacs
        mmtop = GromacsTopFile(top, includeDir=gmx_top_dir)
        #traj = load_dcd(traj, top=gro, nt=None)
        import mdtraj
        traj = mdtraj.load(traj, top=gro)
        #traj = mdtraj.load(traj, top=top)
    else:
        # openmm load amber
        mmtop = AmberPrmtopFile(top)
        traj = load_dcd(traj, top=top, nt=None)

    mmbonds = list(mmtop.topology.bonds())

    # Identify hydrogen bonds
    hbonds = baker_hubbard(traj, mmbonds, distance_cutoff=distance_cutoff, angle_cutoff=angle_cutoff, freq=freq)

    laber = lambda hbond: f'{traj.topology.atom(hbond[0])} -- {traj.topology.atom(hbond[2])}' 
    
    with open(os.path.join(out_dpath, 'hbonds.info'), 'w') as f:
        i = True
        for r in zip(*hbonds):
            if i:
                title = f'Donor  -- Acceptor  --  Distances --  Angle -- Presence'
                print(title)
                f.write(title+'\n')
                i = False
            info = laber(r[0]) + f' -- {str(r[1])} -- {str(r[2])} -- {str(r[3])} '
            print(info)
            f.write(info+'\n')


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. Trajectory file.')
    parser.add_argument('-top', type=str, help='Input, string. Topology file.')
    parser.add_argument('-topd', type=str, help='Input, string. If inp_type is gromacs, we would need to include it.\n'
                                                'A directory in which to look for other files included from the top file\n')
    parser.add_argument('-gro', type=str, default='', help='Input, string. The path to .gro/.pdb file that corresponding to the trajectory.\n'
                                                           'default=""')
    parser.add_argument('-dis', type=float, default=0.25, help='Input, float. Distance_cutoff(nm).\n'
                                                                'default is 0.25 nm')         
    parser.add_argument('-ang', type=float, default=120, help='Input, float. Angle cutoff(°)\n'
                                                                'default is 120 °')
    parser.add_argument('-freq', type=float, default=0, help='Input, float.Return only salt bridge that occur in greater this fraction of the frames in the trajectory.\n'
                                                                'default is 0')
     
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output\n'
                                                                 'default output/')
                                                            
    args = parser.parse_args()

    if len(sys.argv) < 3:
        parser.print_help()

    os.makedirs(args.od, exist_ok=True)
    out_dpath = os.path.abspath(args.od)

    main(args.top, args.traj, args.gro, out_dpath=args.od, distance_cutoff=args.dis, angle_cutoff=args.ang, freq=args.freq, gmx_top_dir=args.topd)
