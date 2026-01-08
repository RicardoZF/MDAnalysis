import pickle
import os
from collections.abc import Iterable


def traj_to_file(traj: object, outdpath: str='output/', outname: str='trajobj.pkl'):
    os.makedirs(outdpath, exist_ok=True)
    f = open(os.path.join(outdpath, outname), 'wb')
    if isinstance(traj, Iterable):
        for t in traj:
            pickle.dump(t, f)
    else:
        pickle.dump(traj, f)


def file_to_traj(input: str='trajobj.pkl'):
    f = open(input, 'rb')
    while True:
        try:
            yield pickle.load(f)
        except:
            f.close()
            break

