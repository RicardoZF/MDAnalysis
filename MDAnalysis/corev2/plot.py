import os
import uuid
import matplotlib.pyplot as plt
import numpy as np


def anal_polt(name, plot_args=(), xlabel='', ylabel='', out_dpath='output/', figsize=(6, 6), dpi=1000, cmap=False):
    """
    plot and save
    :param plot_args:tuple. X axis value, Y axis val value
    :param cmap: np.ndarray. used to plot cmap
    :return: saved png path
    """
    os.makedirs(out_dpath, exist_ok=True)
    png_id = uuid.uuid1()
    png_path = os.path.join(out_dpath, f'{png_id}_{name}.png')

    if type(cmap) is np.ndarray:
        plt.imshow(cmap)
        plt.colorbar(label='contact ratio')
        plt.savefig(png_path, dpi=dpi)

    else:
        plt.figure(figsize=figsize, dpi=dpi)
        plt.plot(*plot_args)
        plt.xlabel(xlabel, size=14)
        plt.ylabel(ylabel, size=14)
        plt.grid()
        plt.savefig(png_path)

    return png_path


def anal_polt_pca(pca, ca_xyz, out_dpath='output/', figsize=(16, 16), dpi=1000):
    os.makedirs(out_dpath, exist_ok=True)
    png_id = uuid.uuid1()
    png_path = os.path.join(out_dpath, f'{png_id}_pca.png')

    plt.scatter(pca[:, 0],pca[:, 1], c=np.arange(ca_xyz.shape[0]))
    plt.colorbar()
    plt.savefig(png_path, dpi=dpi)

    return png_path


def make_plot_file(plt_name, out_dpath='output/'):
    os.makedirs(out_dpath, exist_ok=True)
    png_id = uuid.uuid1()
    png_path = os.path.join(out_dpath, f'{png_id}_{plt_name}.png')
    return png_path


def time_label(n_frames, nt=10, step=0):
    times = np.round(np.arange(1, n_frames+1) * 0.002, 3)
    if nt:
        times = times * nt
    if step:
        times = times * step
