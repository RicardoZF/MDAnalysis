import os
from queue import PriorityQueue
from joblib import PrintTime
import mdtraj as md
import numpy as np
import pandas as pd
from MDAnalysis.core.plot import anal_polt
from MDAnalysis.core.load import load_dcd
from MDAnalysis.utils.util import argument, nptocsv

def main(dcd, top, gro='', nt: int = 10, outdpath='output/', dpi=1000, is_protein=True, dpt=100):

    os.makedirs(outdpath, exist_ok=True)
    if gro:
        traj = load_dcd(dcd, top=gro, is_protein=is_protein, nt=nt)
    else:        
        traj = load_dcd(dcd, top=top, is_protein=is_protein, nt=nt)

    step = traj.n_frames//dpt
    if step:
        traj = traj[::step]

    sasa = md.shrake_rupley(traj)
    sasa_sum = np.sum(sasa, axis=1)

    times = np.arange(1,sasa_sum.shape[0]+1) * 0.002
    # print("DEBUG: sasa_sum.shape[0] == ", sasa_sum.shape[0])
    if nt:
        times = times * nt
    if step:
        times = times * step

    # save csv
    header=('Time (ns)', r'SASA (nm$^{2}$)')
    csv_data = np.c_[times, sasa_sum]
    csv_path = os.path.join(outdpath, 'sasa.csv')
    nptocsv(csv_data, csv_path, header=header)

    anal_polt('sasa', plot_args=(times, sasa_sum), xlabel=header[0], ylabel=header[1], out_dpath=outdpath, dpi=dpi)


if __name__ == '__main__':

    args = argument()

    main(args.traj, args.top, gro=args.gro, outdpath=args.od, is_protein=args.isprot, nt=args.nt, dpt=args.dpt)