"""Turn the cube to each target once (with new seeds after failures) and save the errors.

    cd hm_ddp && uv run python tools/paper/hand_data.py OUT.npz
"""

import sys

import numpy as np

from hm_ddp.examples import inhand

data = {}
for name, target in inhand.TARGETS.items():
    r, seed = inhand.solve(target)
    angle, mm = r.errors
    data.update({f"{name}/angle": angle, f"{name}/mm": mm,
                 f"{name}/info": np.array([seed, -1 if r.start is None else r.start, r.success, r.seconds,
                                           inhand.DT])})
np.savez_compressed(sys.argv[1], **data)
