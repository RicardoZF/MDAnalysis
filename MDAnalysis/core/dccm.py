#!/sugon_store/zhoufan/.miniconda3/envs/automd/bin/python3.9
"""
用于DCCM(计算运动相关性)
"""
import sys, os
import mdtraj as md
import numpy as np
import matplotlib.pyplot as plt
import matplotlib

def main(trajf, topf, output):
  
    #os.makedirs(output,exist_ok=True) 
    # 1. 加载轨迹与拓扑
    traj = md.load(trajf, top=topf)

    # 2. 选择 Cα 原子索引
    ca_idx = traj.top.select('name CA')          # 返回一维 ndarray(int)

    # 3. 以 Cα 为参考进行整体对齐
    traj.superpose(traj, frame=0, atom_indices=ca_idx)

    # 4. 提取 Cα 坐标  (n_frames, n_ca, 3)
    xyz_ca = traj.xyz[:, ca_idx, :] * 10.0  # nm → Å
    n_frames, n_ca = xyz_ca.shape[:2]

    offset = allxyz = xyz_ca
    # print(offset.shape) # (10001, 130, 3)
    # np.cov for x, y, and z, then sum
    ## 这里对数据重新处理了一下，把坐标的三维拆开，然后重新处理成(原子，时间帧)的形式
    ## 例如offset_X是包含了130个列表的变量，每一个列表里面保存了一个原子的X坐标随时间变化的10001个数据
    offset_X, offset_Y, offset_Z = offset[:, :, 0].T, offset[:, :, 1].T, offset[:, :, 2].T
    # print(offset_X.shape) # (130, 10001)
    ## 对每一个维度的数据做协方差矩阵，得到的是一个（130，130）的矩阵
    ## 也即每一个维度上，原子之间的协方差矩阵
    # np.cov for x, y, and z, then sum
    covariance_X = np.cov(offset_X, ddof=0) # /n not /(n‐1)
    covariance_Y = np.cov(offset_Y, ddof=0)
    covariance_Z = np.cov(offset_Z, ddof=0)
    ## 将三个维度相加，得到最终的协方差矩阵
    covariance = covariance_X + covariance_Y + covariance_Z
    # print(covariance_Z.shape) # （130， 130）
    # print(covariance.shape) # （130， 130）
    ## 将协方差矩阵转换为互相关矩阵
    corr=np.zeros((allxyz.shape[1],allxyz.shape[1]))
    for i in range(0,allxyz.shape[1]):
        for j in range(0,allxyz.shape[1]):
            corr[i,j] = covariance[i,j]/np.sqrt(covariance[i,i]*covariance[j,j])
            
    np.save(f"{output}_dccm.npy", corr)
    Cij = corr

    # 可视化
    plt.figure(figsize=(10,8))
    # cmap1 = matplotlib.colors.ListedColormap(['#ff80ff',"#ffabff","#ffd4ff","#fffcff","#d4ffff","#a8ffff","#80ffff"])
    cmap1 = matplotlib.colors.ListedColormap(['#8B008B', '#FF69B4', '#FFC0CB', '#FFFFFF', '#87CEFA', '#1E90FF', '#006400'])
    norm=matplotlib.colors.BoundaryNorm([-1.0,-0.75,-0.5,-0.25,0.25,0.5,0.75,1.0],cmap1.N)
    x=np.array(range(Cij.shape[0]))
    y=np.array(range(Cij.shape[1]))
    z=Cij
    plt.rcParams['font.size'] = 16
    plt.contourf(x,y,z,cmap=cmap1,levels=[-1, -0.75, -0.5,  -0.25, 0.25, 0.5, 0.75, 1],norm=norm)
    plt.colorbar()
    plt.contour(x,y,z,colors="grey",levels=[-1, -0.75, -0.5,  -0.25, 0.25, 0.5, 0.75, 1],linewidths=0.8,linestyles="solid")
    ax=plt.gca()
    # font1 = {'family' : 'Arial',
    #          'weight' : 'normal',
    #          'size'   : 24,
    #          }

    font1 = {
            'weight' : 'normal',
            'size'   : 24,
            }
    ax.set_xlabel("Residue No.",font1,labelpad=15.0)
    ax.set_ylabel("Residue No.",font1,labelpad=15.0),
    ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(25))
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(25))
    ax.set_title("Residue Cross Correlation",fontweight="bold",fontsize=26,pad=20)
    plt.savefig(f"{output}_dccm.png")
    
if __name__ == "__main__":
    if len(sys.argv) < 4:
        print("usage: dssm.py <trajf> <pdb> <out>")
        sys.exit()
    trajf, topf, output = sys.argv[1:4]
    main(trajf, topf, output)
