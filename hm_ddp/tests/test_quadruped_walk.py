import numpy as np

from hm_ddp.examples import quadruped_walk as W
from hm_ddp.examples.systems import anymal


def test_footholds_keep_steps_and_drop_noise():
    _, _, feet = W.start()
    found = np.tile(feet, (200, 1, 1))
    found[50:70, 0, 2] += 0.05  # a step of 20 cm
    found[50:70, 0, 0] += np.linspace(0, 0.2, 20)
    found[70:, 0, 0] += 0.2
    found[90:94, 1, 2] += 0.05  # too short
    found[40:160, 2, 2] += 0.05  # too long: only the part that travels is kept
    found[100:120, 2, 0] += np.linspace(0, 0.2, 20)
    found[120:, 2, 0] += 0.2
    target, swings = W.footholds(found, feet)
    assert swings[0] == [(50, 70)] and swings[1] == swings[3] == []
    (a, b), = swings[2]
    assert b - a == 45 and a <= 100 and b >= 120
    assert np.allclose(target[-1, 0] - feet[0], [0.2, 0, 0], atol=1e-9)
    down = target[..., 2] <= feet[:, 2] + 1e-12
    still = np.abs(np.diff(target[..., :2], axis=0)).max(-1) < 1e-12
    assert (still | ~(down[1:] & down[:-1])).all()  # a foot on the floor does not move


def test_search_walks_and_can_be_sketched():
    search = W.Search(samples=256, threads=4)
    xs = search.run(0, duration=0.8)
    assert np.array_equal(xs, search.run(0, duration=0.8))  # the same seed gives the same walk
    assert xs[-1, 0] > xs[0, 0] + 0.05 and xs[:, 2].min() > 0.4
    model = anymal()
    ref, swings = W.sketch(model, xs, search.x0, search.feet)
    assert ref.shape == xs.shape and np.isfinite(ref).all() and len(swings) == 4
