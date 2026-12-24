import shutil

import numpy as np
import pytest

from hm_ddp.examples.systems import VIEWS, SYSTEMS
from hm_ddp.examples.video import save_video


def test_every_system_has_a_view():
    assert VIEWS.keys() == SYSTEMS.keys()


@pytest.mark.skipif(not shutil.which("ffmpeg"), reason="needs ffmpeg")
def test_save_video(tmp_path):
    model, p, xs, us, _ = SYSTEMS["cart_double_pendulum"]()
    out = tmp_path / "sub" / "v.mp4"
    save_video(model, xs[:21], out, *VIEWS["cart_double_pendulum"], goal=p.xf, hold=0.1, size=(120, 160))
    assert out.stat().st_size > 500
