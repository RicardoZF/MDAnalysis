import types
import mdtraj as mt
import os
from MDAnalysis.utils.util import argument


def remove_water(traj):
    traj = traj.atom_slice(traj.topology.select('not water and (name != "Cl-") and (name != "Na+")'))
    return traj


def load_dcd(dcd, top, is_protein=True, nt=10, chunk=5000):
    """
    :param dcd: {path-like, list of path-like objects}
        Filename or list of filenames containing trajectory files of a single format.
    :param top: {path-like, Trajectory, Topology}
        Most trajectory formats do not contain topology information. Pass in
        either the path to a RCSB PDB file, a trajectory, or a topology to
        supply this information. This option is not required for the .h5, .lh5,
        and .pdb formats, which already contain topology information.
    :param is_protein: bool. remove water and CL-/NA+. Default is True.
    :param nt (int, optional): stride to skip. Defaults to 10.
    :param chunk: int.Number of frames to load at once from disk per iteration.  If 0, load all.

    :return:  mdtaj.Trajectory.
    """
    if not nt:
        nt = None
        
    if isinstance(top, list):
        top = top[0]
    try:
        traj = mt.load(dcd, top=top, stride=nt)
    except MemoryError:
        traj = mt.iterload(dcd, top=top, chunk=chunk, stride=nt)
    if is_protein:
        if isinstance(traj, types.GeneratorType):
            traj_list = []
            for t in traj:
                t = remove_water(t)
                traj_list.append(t)
            traj = mt.join(traj_list)
        else:
            traj = remove_water(traj)
            
    print(f'[INFO] load complete.')
    return traj


def concatenate_trajectories(trajs: list, top: list, 
                             out: str = "output.dcd", 
                             nt: int = 10):
    """Concatenate a list of trajectories.

    Args:
        trajs (list): trajectory file names.
        top (str, optional): topology file path. Defaults to "topology.pdb".
        out (str, optional): output trajectory file path. Defaults to "output.dcd".
        nt (int, optional): stride to skip. Defaults to 10.
    """
    # load trajs and remove waters
    traj_mt_list = []
    for traj_fpath, top_fpath in zip(trajs, top):
        print(f"Reading trajectory {traj_fpath}")
        traj = mt.load(traj_fpath, top=top_fpath, stride=nt)
        traj = traj.atom_slice(traj.topology.select('not water and (name != Cl-) and (name != Na+)'))
        traj_mt_list.append(traj)

    # save a pdb file as topology
    traj_mt_list[0][0].save_pdb(os.path.join(os.path.dirname(out), "topol.pdb"))

    concated_traj = mt.join(traj_mt_list)
    concated_traj.save_dcd(out)

    return None


if __name__ == '__main__':
    args = argument()
    traj = load_dcd(args.traj, args.top, nt=args.nt, is_protein=args.isprot)
    name = 'myself.dcd' if args.o == 'bridge.info' else args.o
    traj.save_dcd(os.path.join(args.od, name))