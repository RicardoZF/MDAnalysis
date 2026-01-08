import sys
import os
import argparse
import numpy as np
from sklearn import decomposition
from sklearn.cluster import KMeans
from collections import Counter
import mdtraj as mt

from MDAnalysis.core.plot import anal_polt_pca
from MDAnalysis.core.load import load_dcd
from MDAnalysis.tools.calculation import rmsd_distance


def anal_pca(dcd: str, top: str, n_components: int = 20) -> \
    tuple((mt.Trajectory, np.ndarray, np.ndarray)):
    """CA coordinates PCA analysis.

    Args:
        dcd (str): Trajectory file.
        n_components ([type]): Number of PCA components. Defaults to 20.
        top (str): Topology file.

    Returns:
        tuple (traj, xyz_transformed, ca_xyz): Returned data.
    """
    traj = load_dcd(dcd, top=top)

    # align frames into reference frame.
    traj.superpose(reference=traj[0])
    ca_indices = traj.topology.select('name CA')
    # only select CA atoms for PCA analysis
    subtraj = traj.atom_slice(ca_indices)
    ca_xyz = subtraj.xyz
    ca_xyz = ca_xyz.reshape(ca_xyz.shape[0], -1)
    xyz_transformed = decomposition.PCA(n_components=n_components).fit_transform(ca_xyz)
    return traj, xyz_transformed, ca_xyz


def kmeans_cluster(traj, xyz_pca, n_clusters=10, out_dpath='output/'):
    """Kmeans clustering.

    Args:
        traj (mt.Trajectory): mdtraj.Trajectory object.
        xyz_pca ([type]): PCA transformed xyz.
        n_clusters (int, optional): Number of clusters. Defaults to 10.
        out_dpath (str, optional): Output directory. Defaults to 'output/'.

    Returns:
        return code: default to 1.
    """
    # clustering object
    kmeans = KMeans(n_clusters=n_clusters, random_state=0).fit(xyz_pca)

    for i in range(n_clusters):
        _dist2center = [rmsd_distance(x, kmeans.cluster_centers_[i]) for x in xyz_pca]
        # find the closest frame to the center of the cluster.
        index = np.argmin(_dist2center)
        os.makedirs(out_dpath, exist_ok=True)

        nframes = Counter(kmeans.labels_)[i]
        output = os.path.join(out_dpath, f'cluster{i}_index{index}_nframes{nframes}.pdb')
        traj[index].save_pdb(output)

    return 1


def main(traj: str, top: str, n_clusters=10, out_dpath='output/', dpi=1000):
    """Main trajectory clustering analysis.

    Args:
        traj (str): trajectory file path.
        top (str): topology file path.
        n_clusters (int, optional): [description]. Defaults to 10.
        out_dpath (str, optional): [description]. Defaults to 'output/'.
        dpi (int, optional): [description]. Defaults to 1000.
    """
    print('[INFO] Step 1. Decomposition PCA')
    traj, pca, ca_xyz = anal_pca(traj, top)
    print('[INFO] Step 2. Plot pca')
    anal_polt_pca(pca, ca_xyz, out_dpath, dpi)
    print('[INFO] Step 3. Clustering')
    kmeans_cluster(traj, pca, out_dpath=out_dpath, n_clusters=n_clusters)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('-traj', type=str, help='Input, string. A dcd file for trajectory')
    parser.add_argument('-top', type=str, help='Input, string. A topology file')
    parser.add_argument('-ncl', type=int, default=10, help='Input, int. The number of clusters for Clustering.\n'
                                                           'Default 10')
    parser.add_argument('-od', type=str, default='output/', help='Output, string. A directory for save output\n'
                                                                 'default output/')
    parser.add_argument('--dpi', type=int, default=1000, help='Int. A dpi for png.\n'
                                                              'Default 1000')

    args = parser.parse_args()

    if len(sys.argv) < 3:
        parser.print_help()

    main(args.traj, args.top, n_clusters=args.clu, out_dpath=args.od, dpi=args.dpi)
