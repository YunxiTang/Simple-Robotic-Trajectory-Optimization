"""One penalty that is both an augmented Lagrangian and a relaxed log barrier.

An inequality ``c <= 0`` with multiplier ``lam > 0`` contributes

    lam * w * phi(c / w),   phi(s) = -log(1 - s)   for s <= s0,
                                     quadratic     for s >  s0  (C2 match)

which is a relaxed log barrier with its wall shifted from 0 to ``w`` and scaled
by ``lam``. Since phi(0) = 0 and phi'(0) = 1, updating ``lam <- lam * phi'(c / w)``
is an augmented Lagrangian step. The quadratic part accepts infeasible iterates.

The wall distance is ``w = tau / max(1, lam)``. After an update, any satisfied
constraint then has ``lam * |c| < tau``, so ``tau`` bounds the complementarity
error as in an interior-point method and can shrink on every outer iteration.

An equality ``e == 0`` uses ``lam * e + e^2 / (2 * tau_eq)``, where ``tau_eq``
follows ``tau`` down to a floor.

Related: penalty/barrier multiplier methods (Ben-Tal and Zibulevsky, 1997).
"""

import numpy as np


class AugmentedBarrier:
    def __init__(self, ineq_shape, eq_shape, tau, lam0=1.0, s0=0.5, lam_min=1e-10, tau_eq_min=1e-4):
        self.tau, self.s0, self.lam_min = tau, s0, lam_min
        self.tau_eq_min = tau_eq_min
        self.lam = np.full(ineq_shape, float(lam0))
        self.lam_eq = np.zeros(eq_shape)

    def _phi(self, s):
        d = 1 - self.s0
        r = s - self.s0
        log = s <= self.s0
        z = np.where(log, 1 - s, 1.0)
        value = np.where(log, -np.log(z), -np.log(d) + r / d + 0.5 * (r / d) ** 2)
        d1 = np.where(log, 1 / z, 1 / d + r / d**2)
        d2 = np.where(log, 1 / z**2, 1 / d**2)
        return value, d1, d2

    def ineq(self, c):
        """Value, first and second derivatives with respect to ``c``."""
        w = self.tau / np.maximum(1.0, self.lam)
        v, d1, d2 = self._phi(c / w)
        return self.lam * w * v, self.lam * d1, self.lam / w * d2

    def eq(self, e):
        tau = max(self.tau, self.tau_eq_min)
        return (
            self.lam_eq * e + e**2 / (2 * tau),
            self.lam_eq + e / tau,
            np.full_like(e, 1 / tau),
        )

    def update(self, c, e):
        """First-order multiplier update."""
        self.lam = np.maximum(self.ineq(c)[1], self.lam_min)
        self.lam_eq = self.eq(e)[1]
