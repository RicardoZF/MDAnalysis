import mdtraj as mt
import os


def load_dcd(dcd, top, is_protein=True, nt=10):
    """
    :param dcd: str. dcd file abs path
    :param top: str. top file abs path
    :param is_protein:
    :return:
    """
    if isinstance(top, list):
        top = top[0]
    try:
        traj = mt.load(dcd, top=top, stride=nt)
    except MemoryError:
        trajs = mt.iterload(dcd, top=top, stride=nt)
        traj_list = []
        for traj in trajs:
            traj = traj.atom_slice(traj.topology.select('not water and (name != "Cl-") and (name != "Na+")'))
            traj_list.append(traj)
        traj = mt.join(traj_list)
        return traj
    if is_protein:
        # 提取蛋白质分子, 去水和离子
        traj = traj.atom_slice(traj.topology.select('not water and (name != "Cl-") and (name != "Na+")'))
    print('[INFO] load complete')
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
