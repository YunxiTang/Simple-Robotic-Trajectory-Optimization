import mujoco
import numpy as np
import pytest

from hm_ddp.statespace import StateSpace

XML = """<mujoco><worldbody>
  <body><freejoint/><geom size=".1"/>
    <body><joint type="hinge"/><geom size=".1"/>
      <body><joint type="ball"/><geom size=".1"/></body></body></body>
</worldbody></mujoco>"""


@pytest.fixture
def setup():
    m = mujoco.MjModel.from_xml_string(XML)
    s, rng = StateSpace(m), np.random.default_rng(0)
    x = s.integrate(np.r_[m.qpos0, np.zeros(m.nv)], rng.normal(size=(20, s.ndx)))
    return m, s, x, rng.normal(size=(20, s.ndx))


def test_matches_mujoco(setup):
    m, s, x, d = setup
    y = s.integrate(x, d)
    for i in range(len(x)):
        q = x[i, : m.nq].copy()
        mujoco.mj_integratePos(m, q, d[i, : m.nv], 1.0)
        np.testing.assert_allclose(y[i, : m.nq], q, atol=1e-12)
        v = np.zeros(m.nv)
        mujoco.mj_differentiatePos(m, v, 1.0, x[i, : m.nq], y[i, : m.nq])
        np.testing.assert_allclose(s.diff(y, x)[i, : m.nv], v, atol=1e-10)


def test_diff_jacobian(setup):
    _, s, x, d = setup
    x0, h = x[::-1], 1e-6
    J = s.diff_jac(s.diff(x, x0))
    for i in range(s.ndx):
        e = h * np.eye(s.ndx)[i]
        fd = (s.diff(s.integrate(x, e), x0) - s.diff(s.integrate(x, -e), x0)) / (2 * h)
        np.testing.assert_allclose(J[:, :, i], fd, atol=1e-6)
