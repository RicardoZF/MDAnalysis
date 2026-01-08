## Intro
An analyzing MD trajectory tool


## Install
    
    pip install -e .


## Dependency
    
    numpy 
    pandas
    matplotlib
    scikit-learn
    mdtraj


## Arguments explained
optional arguments:
  -h, --help  show this help message and exit
  -a A        Input, string.Select analysis type. Option, rmsd rmsf dist cmap
  -traj TRAJ  Input, string. A dcd file for trajectory
  -top TOP    Input, string. A topology file
  -m M        Input, str. Whether calculate min distances. default 1
  -od OD      Output, string. A directory for save output. Default output/
  --dpi DPI   Int. A dpi for png. Default 1000
  
## Running Example
cd MDAnalysis/example/
python MDAnalysis/utils/run.py -a rmsd  -traj MDAnalysis/example/3_25_3/product.dcd -top MDAnalysis/example/3_25_3/cplx_solvate.prmtop -od out_put/
