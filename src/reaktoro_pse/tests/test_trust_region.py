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
"""tests for trust region backend (ReaktoroSurrogateBlock + trust region solver)"""
import numpy as np
import pytest
import cyipopt
from pyomo.environ import Objective, assert_optimal_termination
from idaes.core.util.model_statistics import degrees_of_freedom

from reaktoro_pse.examples import simple_desalination, thermal_precipitation
from reaktoro_pse.parallel_tools.reaktoro_block_manager import ReaktoroBlockManager
from reaktoro_pse.core.reaktoro_surrogate import ReaktoroSurrogateBlockData
from reaktoro_pse.core.util_classes.cyipopt_solver import (
    get_cyipopt_watertap_solver,
    get_reaktoro_solver,
    ReaktoroSolverWrapper,
)
from reaktoro_pse.core.util_classes.trust_region_solver import (
    get_trust_region_stats,
    find_surrogate_blocks,
    ReaktoroTRInterface,
)
from reaktoro_pse.reaktoro_block_config.trust_region_options import SurrogateTypes


def check_desal_results(m):
    assert (
        pytest.approx(m.desal_properties[("scalingTendency", "Gypsum")].value, 1e-3)
        == 0.604051223942643
    )
    assert (
        pytest.approx(m.desal_properties[("osmoticPressure", "H2O")].value, 1e-1)
        == 1548396.415543
    )
    assert pytest.approx(m.desal_properties[("pH", None)].value, 1e-3) == 6.284055
    assert pytest.approx(m.water_recovery.value, 1e-3) == 0.899999
    assert pytest.approx(m.acid_addition.value, 1e-3) == 0.003043


def build_desal(
    parallel_mode=False, use_parallel_mode=True, hess_type=None, monkeypatch=None
):
    if parallel_mode:
        monkeypatch.setattr(
            simple_desalination,
            "ReaktoroBlockManager",
            lambda **kw: ReaktoroBlockManager(
                use_parallel_mode=use_parallel_mode, **kw
            ),
        )
    m = simple_desalination.build_simple_desal(
        hess_type, parallel_mode=parallel_mode, backend="trust_region"
    )
    simple_desalination.initialize(m)
    simple_desalination.setup_optimization(m)
    return m


def surrogate_block(m):
    if m.parallel_block_manager is not None:
        return m.parallel_block_manager.reaktoro_model
    return m.eq_desal_properties.reaktoro_model


@pytest.mark.parametrize(
    "hess_type, surrogate",
    [
        (None, SurrogateTypes.quadratic),  # SR1 default
        ("LBFGS", SurrogateTypes.quadratic),
        ("BFGS", SurrogateTypes.quadratic),
        ("ZeroHessian", SurrogateTypes.linear),
    ],
)
def test_desal_trust_region(hess_type, surrogate):
    m = simple_desalination.main(hess_type=hess_type, backend="trust_region")
    blk = m.eq_desal_properties.reaktoro_model
    assert isinstance(blk, ReaktoroSurrogateBlockData)
    assert blk.surrogate_type == surrogate
    check_desal_results(m)


def test_desal_trust_region_inner_solver_and_tee(capfd):
    """subproblems use watertap ipopt (ma27), gray box options of calling cyipopt
    solver are not passed on, tee shows only trust region log, ipopt_tee shows ipopt"""
    from reaktoro_pse.core.util_classes.trust_region_solver import (
        get_trust_region_inner_solver,
    )

    m = build_desal()
    blk = surrogate_block(m)
    solver = get_cyipopt_watertap_solver(limited_memory=True, max_iter=321)
    inner = get_trust_region_inner_solver(
        blk.trust_region_options, dict(solver.options)
    )
    assert inner.name == "ipopt-watertap"
    assert inner.options["max_iter"] == 321
    for opt in ("linear_solver", "hessian_approximation", "print_user_options"):
        assert opt not in inner.options
    assert not any(k.startswith("limited_memory_") for k in inner.options)

    capfd.readouterr()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    check_desal_results(m)
    out = capfd.readouterr().out
    assert "theta" in out and "Trust region:" in out
    assert "Ipopt" not in out and "EXIT:" not in out
    # settings are shown before iteration log, inner solver options are listed
    assert "Reaktoro trust region method" in out
    assert out.index("globalization_strategy") < out.index("theta")
    assert "max_iter                   = 321" in out
    assert "param_filter_gamma_theta" in out and "funnel_param_eta" not in out
    stats = get_trust_region_stats(result)
    assert stats["inner_solver"] == "ipopt-watertap"
    assert all(isinstance(i, int) for i in stats["inner_iterations"])

    simple_desalination.initialize(m)
    capfd.readouterr()
    result = solver.solve(m, tee=False, ipopt_tee=True)
    assert_optimal_termination(result)
    out = capfd.readouterr().out
    assert "EXIT:" in out
    assert "Trust region:" not in out
    assert "Reaktoro trust region method" not in out


def test_desal_trust_region_stats_and_cleanup():
    m = build_desal()
    blk = surrogate_block(m)
    solver = get_cyipopt_watertap_solver()
    assert isinstance(solver, ReaktoroSolverWrapper)
    result = solver.solve(m)
    assert_optimal_termination(result)
    check_desal_results(m)

    stats = get_trust_region_stats(result)
    assert stats is solver.trust_region_stats
    assert stats["termination_condition"] == "optimal"
    assert stats["outer_iterations"] == len(stats["iterations"]) - 1
    assert (
        stats["accepted_steps"] + stats["rejected_steps"] == stats["outer_iterations"]
    )
    assert stats["inner_solves"] == stats["outer_iterations"]
    assert stats["inner_iterations_total"] == sum(stats["inner_iterations"])
    # one reaktoro solve at start and one per trial point
    assert stats["reaktoro_solves"] == stats["outer_iterations"] + 1
    assert stats["reaktoro_failures"] == 0
    for key in ("feasibility", "trust_radius", "step_norm", "rejected"):
        assert key in stats["iterations"][0]
    assert "inner_status" in stats["iterations"][1]
    # criticality measure is computed at accepted iterates once theta is small, and is
    # small at the solution
    chis = [
        it["criticality"]
        for it in stats["iterations"][1:]
        if it.get("criticality") is not None
    ]
    assert chis and chis[-1] <= 1e-3

    # trust region components are removed, user objective restored
    assert not blk.elastic_mode
    assert all(
        "tr_" not in c.local_name for c in blk.component_objects(descend_into=False)
    )
    objs = list(m.component_data_objects(Objective, active=True))
    assert objs == [m.objective]
    assert find_surrogate_blocks(m) == [blk]


def test_graybox_has_no_trust_region_stats():
    m = simple_desalination.build_simple_desal(None)
    simple_desalination.initialize(m)
    solver = get_reaktoro_solver()
    result = solver.solve(m)
    assert_optimal_termination(result)
    assert get_trust_region_stats(result) is None
    assert solver.trust_region_stats is None


def test_degrees_of_freedom_same_as_graybox():
    m_gb = simple_desalination.build_simple_desal(None, backend="graybox")
    m_tr = simple_desalination.build_simple_desal(None, backend="trust_region")
    assert degrees_of_freedom(m_tr) == degrees_of_freedom(m_gb)
    simple_desalination.setup_optimization(m_gb)
    simple_desalination.setup_optimization(m_tr)
    assert degrees_of_freedom(m_tr) == degrees_of_freedom(m_gb)


def test_surrogate_matches_truth_at_expansion_point():
    m = build_desal()
    blk = surrogate_block(m)
    get_cyipopt_watertap_solver().solve(m)
    w0 = blk.expansion_point
    y, J = blk.evaluate_truth(w0)
    np.testing.assert_allclose(blk.surrogate_outputs(w0), y, rtol=1e-10)
    # gradient of the surrogate at w0 is the reaktoro jacobian
    for i in range(len(w0)):
        h = 1e-6 * max(abs(w0[i]), 1e-12)
        wp, wm = w0.copy(), w0.copy()
        wp[i] += h
        wm[i] -= h
        fd = (blk.surrogate_outputs(wp) - blk.surrogate_outputs(wm)) / (2 * h)
        np.testing.assert_allclose(
            fd, J[:, i], rtol=1e-5, atol=1e-8 * np.max(np.abs(J))
        )


def test_reaktoro_failure_at_trial_point_rejects_step():
    m = build_desal()
    blk = surrogate_block(m)
    original = blk.evaluate_truth
    calls = {"n": 0}

    def failing(w=None):
        calls["n"] += 1
        if calls["n"] == 2:  # first trial point
            raise cyipopt.CyIpoptEvaluationError()
        return original(w)

    blk.evaluate_truth = failing
    try:
        result = get_cyipopt_watertap_solver().solve(m)
    finally:
        del blk.evaluate_truth
    assert_optimal_termination(result)
    stats = get_trust_region_stats(result)
    assert stats["reaktoro_failures"] == 1
    assert stats["rejected_steps"] >= 1
    assert stats["iterations"][1]["rejected"]
    check_desal_results(m)


@pytest.mark.parametrize("floor_type", ["additive", "clip"])
def test_input_zero_floor(floor_type):
    m = build_desal()
    blk = surrogate_block(m)
    opts = blk.trust_region_options
    opts.input_zero_floor = 1e-6
    opts.input_zero_floor_type = floor_type
    a = blk.input_floor_values()
    # log inputs (pH etc.) have no floor
    assert np.all(a[blk._log_inputs] == 0)
    i = int(np.argmax(a))
    assert a[i] > 0
    sf = blk.input_scaling()[i]
    assert a[i] == pytest.approx(opts.input_zero_floor / (sf if sf > 0 else 1))
    w = blk.input_values()
    w[i] = 0.0
    w_rkt, flat = blk.apply_input_floor(w)
    has_floor = a > 0
    assert w_rkt[i] == pytest.approx(a[i])
    np.testing.assert_array_equal(w_rkt[~has_floor], w[~has_floor])
    if floor_type == "additive":
        # jacobian is unchanged, no kink at the floor
        assert not flat.any()
        np.testing.assert_allclose(w_rkt[has_floor], w[has_floor] + a[has_floor])
    else:
        assert flat[i]
        above = w >= a
        np.testing.assert_array_equal(w_rkt[above], w[above])
        _, J = blk.evaluate_truth(w)
        assert np.all(J[:, i] == 0)
    opts.input_zero_floor = 0.0
    w_rkt, flat = blk.apply_input_floor(w)
    np.testing.assert_array_equal(w_rkt, w)
    assert not flat.any()


def test_adaptive_input_floor_columns():
    m = build_desal()
    blk = surrogate_block(m)
    opts = blk.trust_region_options
    opts.input_zero_floor = 1e-6
    opts.input_zero_floor_type = "adaptive"
    a = blk.input_floor_values()
    i = int(np.argmax(a))
    w = blk.input_values()
    w[i] = 0.0
    y, J = blk.evaluate_truth(w)
    osf = blk.output_scaling()
    osf[osf <= 0] = 1
    scale = np.maximum(np.abs(y), 1 / osf)
    # plausible column below floor is kept
    J_small = J.copy()
    J_small[:, i] = 0.5 * opts.input_zero_floor_jacobian_limit * scale / a[i]
    assert not blk.implausible_trace_columns(w, y, J_small)[i]
    # implausibly large column below floor is zeroed
    J_big = J.copy()
    J_big[0, i] = 10 * opts.input_zero_floor_jacobian_limit * scale[0] / a[i]
    flat = blk.implausible_trace_columns(w, y, J_big)
    assert flat[i]
    # inputs above floor are never zeroed
    w_above = blk.input_values()
    w_above[i] = 2 * a[i]
    assert not blk.implausible_trace_columns(w_above, y, J_big).any()


def test_model_slack_weight_increase():
    m = build_desal()
    blk = surrogate_block(m)
    opts = blk.trust_region_options
    interface = ReaktoroTRInterface(m, [blk], None, opts)
    assert interface.model_slack_weight() is None
    blk.enable_elastic()
    try:
        assert interface.model_slack_weight() == pytest.approx(opts.model_slack_weight)
        weight = opts.model_slack_weight
        while weight * opts.model_slack_weight_increase <= opts.model_slack_weight_max:
            assert interface.increase_model_slack_weight()
            weight *= opts.model_slack_weight_increase
            assert interface.model_slack_weight() == pytest.approx(weight)
        assert interface.model_slack_weight() == pytest.approx(
            opts.model_slack_weight_max
        )
        assert not interface.increase_model_slack_weight()
    finally:
        blk.disable_elastic()
    # weight is reset when elastic components are rebuilt (next solve)
    blk.enable_elastic()
    try:
        assert interface.model_slack_weight() == pytest.approx(opts.model_slack_weight)
    finally:
        blk.disable_elastic()


@pytest.mark.parametrize("mode", ["fixed", "adaptive"])
def test_elastic_penalty_modes(mode):
    m = build_desal()
    surrogate_block(m).trust_region_options.elastic_penalty_mode = mode
    result = get_cyipopt_watertap_solver().solve(m)
    assert_optimal_termination(result)
    check_desal_results(m)


@pytest.mark.parametrize("keep", [False, True])
def test_keep_surrogate_curvature(keep):
    m = build_desal()
    blk = surrogate_block(m)
    blk.trust_region_options.keep_surrogate_curvature = keep
    # only count reset at start of solve, not resets after large steps
    blk.trust_region_options.curvature_reset_step = 1e10
    calls = {"n": 0}
    original = blk.reset_curvature

    def counting():
        calls["n"] += 1
        return original()

    blk.reset_curvature = counting
    try:
        result = get_cyipopt_watertap_solver().solve(m)
    finally:
        del blk.reset_curvature
    assert_optimal_termination(result)
    assert calls["n"] == (0 if keep else 1)


def test_backend_mismatch_with_manager_raises(monkeypatch):
    monkeypatch.setattr(
        simple_desalination,
        "ReaktoroBlockManager",
        lambda **kw: ReaktoroBlockManager(use_parallel_mode=False),
    )
    with pytest.raises(ValueError, match="differs from ReaktoroBlockManager backend"):
        simple_desalination.build_simple_desal(
            None, parallel_mode=True, backend="trust_region"
        )


@pytest.mark.parametrize("use_parallel_mode", [False, True])
def test_desal_trust_region_manager(monkeypatch, use_parallel_mode):
    m = build_desal(
        parallel_mode=True, use_parallel_mode=use_parallel_mode, monkeypatch=monkeypatch
    )
    try:
        blk = surrogate_block(m)
        assert isinstance(blk, ReaktoroSurrogateBlockData)
        result = get_cyipopt_watertap_solver().solve(m)
        assert_optimal_termination(result)
        check_desal_results(m)
        assert get_trust_region_stats(result)["number_of_surrogate_blocks"] == 1
    finally:
        m.parallel_block_manager.terminate_workers()


@pytest.mark.parametrize("parallel_mode", [False, True])
def test_thermal_precipitation_trust_region(parallel_mode):
    m = thermal_precipitation.main(
        hess_type="BFGS_mod", backend="trust_region", parallel_mode=parallel_mode
    )
    try:
        assert (
            pytest.approx(
                m.precipitation_properties[("speciesAmount", "Calcite")].value, 1e-2
            )
            == 8.38746210798396e-05
        )
        assert (
            pytest.approx(
                m.precipitation_properties[("vaporPressure", "H2O(g)")].value, 1e-3
            )
            == 12166.985206776764
        )
        assert (
            pytest.approx(m.precipitation_properties[("pH", None)].value, 1e-3)
            == 6.965357182573612
        )
        assert pytest.approx(m.Q_heating.value, abs=4e4) == 123.99859118830717 * 1000
    finally:
        if m.parallel_block_manager is not None:
            m.parallel_block_manager.terminate_workers()
