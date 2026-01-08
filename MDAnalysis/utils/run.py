import sys, os
import argparse
import numpy as np

from MDAnalysis.core import cluster, dssp, angles, hbonds, salt_bridge, rmsd, rmsf, sasa
# from MDAnalysis.core.rmsd import anal_rmsd
# from MDAnalysis.core.rmsf import anal_rmsf
from MDAnalysis.core.plot import anal_polt
from MDAnalysis.core.distances import calculate_distances
from MDAnalysis.core.load import concatenate_trajectories


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-a', type=str, help='Input, string.Select analysis type.\n'
                                             'Option, rmsd rmsf dist cmap cluster join dssp hbonds bridge'
                                             'angle1(angles) angle2(dihedral_angles) sasa')
    parser.add_argument('-traj', type=str, nargs="+", help='Input, list of string. '
                                                           'A list of dcd files (md trajectories).')
    parser.add_argument('-top', type=str, nargs="+", help='Input, string. A list of topology files.')
    parser.add_argument('-m', type=int, default=1, help='Input, int. Whether calculate min distances.\n'
                                                        'Default 1')
    parser.add_argument('--index0', type=int, default=1, help='Int. Rmsf option, Output residue index start with index0.\n'
                                                              'Default 1.')

    parser.add_argument('-ncl', type=int, default=10, help='Input, int. The number of clusters for Clustering.\n'
                                                           'Default 10')
    parser.add_argument('-res', type=str, default='', help="Input,string. Range residues queries for dssp."
                                                           "split with , eg. 10,50 \n"
                                                           "Default is \"\"")
    parser.add_argument('-ai', type=str, nargs="+", help='Input, string. The atom indices for '
                                                         'compute angles-need 3 atom'
                                                         'or compute dihedral_angles-need 4 atom')

    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output.\n'
                                                                 'Default output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')
    parser.add_argument('-bridgei', type=str, default='gromacs', help='Input, string.Salt bridge opition. Choose "gromacs" or "amber"\n'
                                                                      'default to "gromacs"')
    parser.add_argument('-gro', type=str, default='', help='Input, string.Salt bridge opition.The path to .gro file for gromacs.\n'
                                                           'default=""')
    parser.add_argument('-dis', type=float, default=0.35, help='Input, float.Salt bridge/HBonds opition.Distance_cutoff.\n'
                                                                'default is 0.35')         
    parser.add_argument('-char', type=float, default=0.5, help='Input, float.Salt bridge opition. Charge cutoff .\n'
                                                                'default is 0.5')
    parser.add_argument('-ang', type=float, default=120, help='Input, float. HBonds opition. Angle cutoff (°) \n'
                                                                'default is 120 °')
 
    parser.add_argument('-freq', type=float, default=0, help='Input, float.Salt bridge opition. Return only salt bridge that occur \n'
                                                                    'in greater this fraction of the frames in the trajectory.\n'
                                                                    'default is 0')
    parser.add_argument('-topd', type=str, help='Input, string.Salt bridge opition. If inp_type is gromacs, we would need to include it.\n'
                                                'A directory in which to look for other files included from the top file\n')                                        
    parser.add_argument('-nt', type=int, default=10, help='Int, default=10. Only read every stride-th frame.')
    parser.add_argument('-isprot', type=bool, default=True, help='Bool, default is ∏True. Select topology for not water and not Cl- and not Na+.')
    parser.add_argument('--dpt', type=int, default=100, help='Int, default=100. Data point nums.')

    args = parser.parse_args()

    os.makedirs(args.od, exist_ok=True)
    out_dpath = os.path.abspath(args.od)

    residues = args.res.split(',') if args.res else None

    angle_index = [i.split(',') for i in args.ai] if args.ai else None

    anal_types = ('rmsd', 'rmsf', 'dist', 'cmap', 'cluster', 'join', 'dssp', 'angle1', 'angle2', 'hbonds', 'bridge', 'sasa')
    if len(sys.argv) < 3 or args.a not in anal_types:
        parser.print_help()
        sys.exit(0)

    if args.a in ('angle1', 'angle2') and not isinstance(angle_index, list):
        parser.print_help()
        sys.exit(0)

    if args.a == 'rmsd':
        rmsd.main(args.traj[0], args.top[0], outdpath=args.od)
    elif args.a == 'rmsf':
        rmsf.main(args.traj[0], args.top[0], outdpath=args.od, index0=args.index0)
    elif args.a == 'dist':
        dist = calculate_distances(args.traj[0], args.top[0], cal='dist', is_min=args.m)
        png_path = anal_polt('dist', plot_args=(np.arange(len(dist)), dist), xlabel='Frames (*100ps)', ylabel='Distance (nm)', out_dpath=args.od, dpi=args.dpi)
    elif args.a == 'cmap':
        cmap = calculate_distances(args.traj[0], args.top[0], cal='cmap', cutoff=0.8)
        png_path = anal_polt('cmap', cmap=cmap, out_dpath=args.od, dpi=args.dpi)
    elif args.a == 'cluster':
        cluster.main(args.traj[0], args.top[0], n_clusters=args.ncl, out_dpath=args.od, dpi=args.dpi)
    elif args.a == 'join':
        out_fpath = os.path.join(args.od, "concatenated_trajs.dcd")
        os.makedirs(args.od, exist_ok=True)
        # concate trajectories together
        concatenate_trajectories(args.traj, args.top, out_fpath)
    elif args.a == 'dssp':
        dssp.main(args.traj, args.top, residues=residues, out_dpath=args.od, dpi=args.dpi)
    elif args.a in ('angle1', 'angle2'):
        angles.main(angle_type=args.a, traj_file=args.traj, top=args.top,
                    angle_index=angle_index, od=args.od, dpi=args.dpi)
    elif args.a == 'hbonds':
        hbonds.main(args.top, args.traj, args.gro, out_dpath=args.od, distance_cutoff=args.dis, angle_cutoff=args.ang, freq=args.freq, gmx_top_dir=args.topd)

    elif args.a == 'bridge':
        salt_bridge.main(args.top, args.traj, args.gro, out_dpath=args.od, distance_cutoff=args.dis, charge_cutoff=args.char, freq=args.freq, gmx_top_dir=args.topd)

    elif args.a == 'sasa':
        sasa.main(args.traj, args.top, gro=args.gro, outdpath=args.od, is_protein=args.isprot, nt=args.nt, dpt=args.dpt)