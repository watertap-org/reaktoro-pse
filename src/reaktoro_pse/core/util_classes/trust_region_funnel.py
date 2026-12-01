#################################################################################
# WaterTAP Copyright (c) 2020-2026, The Regents of the University of California,
# through Lawrence Berkeley National Laboratory, Oak Ridge National Laboratory,
# National Laboratory of the Rockies, and National Energy Technology
# Laboratory (subject to receipt of any required approvals from the U.S. Dept.
# of Energy). All rights reserved.
#
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license
# information, respectively. These files are also available online at the URL
# "https://github.com/watertap-org/reaktoro-pse/"
#################################################################################
"""Funnel globalization for the trust region method, used when the installed pyomo
does not provide pyomo.contrib.trustregion.funnel (pyomo < 6.10.1).

Copy of pyomo.contrib.trustregion.funnel.Funnel (Pyomo, 3-clause BSD license,
Copyright (c) 2008-2026 National Technology and Engineering Solutions of Sandia, LLC),
which implements Hameed et al. (https://doi.org/10.1002/aic.70258). Logic is unchanged.

The funnel keeps a scalar upper bound phi on feasibility theta instead of a filter:
    - inside funnel (theta+ <= phi): f-step if switching (f decrease >= mu_s theta^2)
      and Armijo (f decrease >= eta * radius), theta-step if theta+ <= beta phi,
      otherwise reject
    - outside funnel: relaxed theta-step if switching holds and theta+ <= kappa_r phi
    - after theta-step phi = max(phi_min, (1 - kappa_f) theta+ + kappa_f phi)
"""


class Funnel:
    """Scalar funnel tracker for trust region funnel method"""

    def __init__(
        self,
        phi_init,
        f_best_init,
        phi_min,
        kappa_f,
        kappa_r,
        alpha,
        beta,
        mu_s,
        eta,
    ):
        self.phi = max(phi_min, phi_init)
        self.f_best = f_best_init
        self.phi_min = phi_min
        self.kappa_f = kappa_f
        self.kappa_r = kappa_r
        self.alpha = alpha  # declared by pyomo, not used
        self.beta = beta
        self.mu_s = mu_s
        self.eta = eta

    def _inside_funnel(self, theta_new):
        return theta_new <= self.phi

    def _switching(self, f_old, f_new, theta_old):
        return (f_old - f_new) >= self.mu_s * ((theta_old) ** 2)

    def _armijo(self, f_old, f_new, delta):
        return (f_old - f_new) >= self.eta * delta

    def _theta_shrink(self, theta_new):
        return theta_new <= self.beta * self.phi

    def classify_step(self, theta_old, theta_new, f_old, f_new, delta):
        """Return 'f', 'theta', 'theta-relax' or 'reject' for the trial point."""
        if self._inside_funnel(theta_new):
            if self._switching(f_old, f_new, theta_old):
                return "f" if self._armijo(f_old, f_new, delta) else "reject"
            return "theta" if self._theta_shrink(theta_new) else "reject"
        if (
            self._switching(f_old, f_new, theta_old)
            and theta_new <= self.kappa_r * self.phi
        ):
            return "theta-relax"
        return "reject"

    def accept_f(self, theta_new, f_new):
        if f_new < self.f_best:
            self.f_best = f_new

    def accept_theta(self, theta_new):
        kf = self.kappa_f
        self.phi = max(self.phi_min, (1 - kf) * theta_new + kf * self.phi)
