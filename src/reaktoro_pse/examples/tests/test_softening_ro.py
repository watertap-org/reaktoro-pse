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
"""large step tests on softening -> acidification -> RO concentrate example

Each scenario makes a large change between solves, which is common in watertap
(recovery sweeps, spec changes, optimization from a far starting point). Results of
square problems are compared to the gray box solution.
"""
import pytest
from pyomo.environ import value

from reaktoro_pse.examples import softening_ro
from reaktoro_pse.core.util_classes.trust_region_solver import find_surrogate_blocks

BACKENDS = [
    ("graybox", None),
    ("trust_region", "filter"),
    ("trust_region", "funnel"),
]


def build(backend, strategy, recycle):
    m = softening_ro.build_model(hess_type="SR1", backend=backend, recycle=recycle)
    for blk in find_surrogate_blocks(m):
        blk.trust_region_options.globalization_strategy = strategy
        blk.trust_region_options.verbose = False
    return m


@pytest.mark.parametrize("backend, strategy", BACKENDS)
def test_recovery_steps_at_scaling_limit(backend, strategy):
    """acid dose set by RO calcite scaling tendency limit, so recovery moves acid dose
    through steep titration curve (little alkalinity left after softening), first
    solve starts from fixed dose initialization far from the specs"""
    m = build(backend, strategy, recycle=False)
    softening_ro.initialize(m, recovery=0.5)
    softening_ro.solve(m, softening_pH=9.5, ro_calcite_scaling=1.0, tee=False)
    for r in (0.85, 0.5, 0.9):
        softening_ro.recovery_step(m, r, tee=False)
    res = softening_ro.get_results(m)
    assert res["recovery"] == pytest.approx(0.9)
    assert res["RO calcite scaling tendency"] == pytest.approx(1.0, rel=1e-5)
    assert res["softening pH"] == pytest.approx(9.5, rel=1e-6)
    assert res["lime dose (mol/s)"] == pytest.approx(3.168e-3, rel=1e-3)
    assert res["acid dose (mol/s)"] == pytest.approx(4.1e-5, rel=2e-2)
    assert res["acid pH"] == pytest.approx(7.7999, rel=1e-4)


@pytest.mark.parametrize("backend, strategy", BACKENDS)
def test_softening_ph_steps_with_recycle(backend, strategy):
    """softening pH spec changed by up to 2.2 between solves with brine recycle, so all
    reaktoro inputs move, acid dose is near its bound (lb 0) at low softening pH"""
    m = build(backend, strategy, recycle=True)
    softening_ro.initialize(m, recovery=0.5)
    softening_ro.solve(m, softening_pH=8.2, acid_pH=8.0, tee=False)
    for ph in (10.0, 8.3, 10.5):
        softening_ro.softening_ph_step(m, ph, tee=False)
    res = softening_ro.get_results(m)
    assert res["softening pH"] == pytest.approx(10.5, rel=1e-6)
    assert res["acid pH"] == pytest.approx(8.0, rel=1e-6)
    assert res["lime dose (mol/s)"] == pytest.approx(3.368e-3, rel=1e-3)
    assert res["acid dose (mol/s)"] == pytest.approx(3.86e-4, rel=1e-2)


@pytest.mark.parametrize(
    "strategy", ["filter", "funnel"]
)  # graybox fails this case (restoration failure)
def test_optimize_from_low_recovery_with_recycle(strategy):
    """optimization started at recovery 0.3, optimum is at recovery ~0.87 with RO
    scaling tendency limits active"""
    m = build("trust_region", strategy, recycle=True)
    softening_ro.initialize(m, recovery=0.3)
    softening_ro.solve(m, softening_pH=8.5, acid_pH=8.0, tee=False)
    softening_ro.setup_optimization(m)
    softening_ro.optimize(m, tee=False)
    res = softening_ro.get_results(m)
    assert res["recovery"] == pytest.approx(0.872, abs=5e-3)
    assert res["RO calcite scaling tendency"] <= 1 + 1e-4
    assert res["RO gypsum scaling tendency"] == pytest.approx(1.0, rel=1e-4)
    assert value(m.objective) == pytest.approx(-0.556, abs=5e-3)
