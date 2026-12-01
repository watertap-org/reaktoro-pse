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
"""Trust region filter method for models with ReaktoroSurrogateBlocks.

The algorithm is the trust region filter method of pyomo.contrib.trustregion
(Eason & Biegler 2016, 2018, Yoshio & Biegler 2021). Filter, iteration logger and options
are imported from pyomo, the main loop (trust_region_method) is a copy of
pyomo.contrib.trustregion.TRF.trust_region_method with these changes:
    - takes an interface instance (pyomo creates its own TRFInterface, which clones the
      model, counts fixed variables as degrees of freedom, puts the trust region on
      decision variables and does not support square problems)
    - surrogate is rebuilt before trust region bounds are set (bounds depend on the
      expansion point)
    - first step norm is inf, so at least one subproblem is solved
    - trial point has to be acceptable to the current iterate as well as the filter
      (Fletcher-Leyffer), pyomo only checks the filter
    - restoration step: a rejected step that needed elastic slack (subproblem is
      infeasible within the trust region) is accepted while the elastic gap decreases,
      the filter is reset and quadratic curvature is reset. Rejection shrinks the
      radius from min(step, radius), a restoration step that improved feasibility and
      was limited by the radius expands it
    - model slack: if an inner solve fails, it is retried with l1 penalized slack on
      surrogate equations (subproblem infeasible for any inputs, e.g. fixed spec far
      from the expansion point with an input at its bound). Slack is excluded from
      theta (it is not surrogate error) and counted in the elastic gap, and is fixed at
      zero again once not needed. Termination requires zero slack
    - trial point that satisfies the termination test is not rejected (theta noise
      below reaktoro tolerance otherwise gets converged points rejected by the filter)
    - no model.display() on exit, returns termination status and statistics
    - adaptive elastic penalty update after accepted steps
ReaktoroTRInterface replaces pyomo's TRFInterface for reaktoro surrogate blocks.
"""

import logging
import os
import tempfile
import time
import numpy as np
import idaes.logger as idaeslog
import idaes.core.util.scaling as iscale
from pyomo.contrib.trustregion.filter import Filter, FilterElement

try:  # pyomo >= 6.10.1
    from pyomo.contrib.trustregion.funnel import Funnel
except ImportError:  # pragma: no cover
    from reaktoro_pse.core.util_classes.trust_region_funnel import Funnel
from pyomo.contrib.trustregion.util import IterationLogger
from pyomo.common.modeling import unique_component_name
from pyomo.environ import (
    Block,
    Objective,
    Param,
    Var,
    value,
    minimize,
    maximize,
    check_optimal_termination,
)
from pyomo.opt import SolverResults, SolverStatus, TerminationCondition

from reaktoro_pse.core.reaktoro_surrogate import ReaktoroSurrogateBlockData
from reaktoro_pse.reaktoro_block_config.trust_region_options import (
    TrustRegionOptions,
    ElasticPenaltyModes,
)

__author__ = "Alexander V. Dudchenko"
_log = idaeslog.getLogger(__name__)

try:
    import cyipopt

    _TRUTH_ERRORS = (cyipopt.CyIpoptEvaluationError, RuntimeError, ValueError)
except ImportError:  # pragma: no cover
    _TRUTH_ERRORS = (RuntimeError, ValueError)


def find_surrogate_blocks(model):
    """active ReaktoroSurrogateBlocks in model (including model itself)"""
    blocks = []
    if isinstance(model, ReaktoroSurrogateBlockData) and model.active:
        blocks.append(model)
    for blk in model.component_data_objects(Block, active=True, descend_into=True):
        if isinstance(blk, ReaktoroSurrogateBlockData):
            blocks.append(blk)
    return blocks


def get_trust_region_stats(results):
    """trust region statistics of a solve, None for solves without trust region"""
    return getattr(getattr(results, "solver", None), "trust_region", None)


class ReaktoroTRInterface:
    """Trust region interface for models with reaktoro surrogate blocks, implements the
    methods of pyomo.contrib.trustregion.interface.TRFInterface used by the main loop"""

    def __init__(
        self, model, surrogate_blocks, inner_solver, config, tee=False, solve_kwds=None
    ):
        self.model = model
        self.blocks = surrogate_blocks
        self.inner_solver = inner_solver
        self.config = config
        # tee shows trust region iteration log, inner (ipopt) output is shown with
        # ipopt_tee (trust region option or solve keyword)
        self.solve_kwds = {} if solve_kwds is None else dict(solve_kwds)
        self.verbose = bool(tee or config.verbose)
        self.inner_tee = bool(self.solve_kwds.pop("ipopt_tee", config.ipopt_tee))
        self.inner_solves = 0
        self.consecutive_failed_inner_solves = 0
        self._last_accepted_gap = None
        self.stats = {
            "inner_iterations": [],
            "inner_status": [],
            "inner_message": [],
            "inner_time": [],
            "truth_time": [],
            "reaktoro_failures": [],
            "theta_per_block": [],
            "elastic_gap": [],
            "elastic_penalty": [],
            "model_slack": [],
            "model_slack_on": [],
            "criticality": [],
            "model_slack_enabled": 0,
            "reanchor_steps": 0,
            "partial_reanchors": 0,
            "model_slack_weight_increases": 0,
        }
        self.total_reaktoro_solves = 0
        self.total_reaktoro_failures = 0
        self._last_iteration_count = None
        self._objective_component = None
        self._rho = None
        self._user_objective = None
        self._sense = 1
        self._variables = None
        self.previous_model_state = None
        self._current_radius = config.trust_radius
        # accepted truth (inputs, outputs, jacobian) per block, and trial truth
        self.accepted_truth = {}
        self.trial_truth = {}
        self.partial_reanchor = False

    ####################################################################################
    # setup and clean up
    def _setup_objective(self):
        objs = list(
            self.model.component_data_objects(Objective, active=True, descend_into=True)
        )
        if len(objs) > 1:
            raise ValueError(
                "Trust region solve supports models with at most one active objective"
            )
        rho = self.config.elastic_penalty
        self._rho = Param(mutable=True, initialize=rho)
        self._rho_name = unique_component_name(
            self.model, "_reaktoro_trf_elastic_penalty"
        )
        self.model.add_component(self._rho_name, self._rho)
        penalty = sum(blk.enable_elastic() for blk in self.blocks)
        if objs:
            self._user_objective = objs[0]
            self._sense = 1 if self._user_objective.sense == minimize else -1
            obj_sf = iscale.get_scaling_factor(self._user_objective, default=1)
            expr = (
                self._sense * self._user_objective.expr + self._rho / obj_sf * penalty
            )
            self._user_objective.deactivate()
        else:
            obj_sf = None
            expr = self._rho * penalty
        self._obj_name = unique_component_name(self.model, "_reaktoro_trf_objective")
        self._objective_component = Objective(expr=expr, sense=minimize)
        self.model.add_component(self._obj_name, self._objective_component)
        if obj_sf is not None:
            iscale.set_scaling_factor(self._objective_component, obj_sf)

    def restore(self):
        """remove trust region components, reactivate user objective"""
        for blk in self.blocks:
            blk.disable_elastic()
        if self._objective_component is not None:
            self.model.del_component(self._objective_component)
            self._objective_component = None
        if self._rho is not None:
            self.model.del_component(self._rho)
            self._rho = None
        if self._user_objective is not None:
            self._user_objective.activate()

    def objective_value(self):
        if self._user_objective is None:
            return 0.0
        return self._sense * value(self._user_objective.expr)

    ####################################################################################
    # truth model
    def _evaluate_truth(self, blk, w):
        self.total_reaktoro_solves += 1
        return blk.evaluate_truth(w)

    def _theta(self, blk, truth_outputs):
        """surrogate error, relative to output magnitude (or 1/scaling factor for
        outputs near zero), so it does not depend on output units or on outputs
        without scaling factors (same idea as input step scale)"""
        sf = blk.output_scaling()
        sf[sf <= 0] = 1
        scale = np.maximum(np.abs(truth_outputs), 1 / sf)
        # surrogate error only, model slack (deliberate violation of surrogate
        # equations) is tracked by elastic gap, otherwise radius control treats it as
        # model error and shrinks the radius while slack is being removed
        model = blk.output_values() - blk.model_slack_values()
        return float(np.sum(np.abs(model - truth_outputs) / scale))

    ####################################################################################
    # methods used by trust region main loop (same as TRFInterface)
    def initializeProblem(self):
        """evaluate reaktoro at current inputs, build surrogates and elastic trust region,
        returns (objective, feasibility)"""
        theta = 0.0
        for blk in self.blocks:
            w = blk.input_values()
            outputs, jacobian = self._evaluate_truth(blk, w)
            if not self.config.keep_surrogate_curvature:
                blk.reset_curvature()
            blk.set_expansion_point(w, outputs, jacobian)
            blk.set_constraint_scaling()
            self.accepted_truth[blk] = (w, outputs, jacobian)
            theta += self._theta(blk, outputs)
        self._setup_objective()
        self._variables = [
            v
            for v in self.model.component_data_objects(Var, descend_into=True)
            if not v.fixed
        ]
        return self.objective_value(), theta

    def updateDecisionVariableBounds(self, radius):
        for blk in self.blocks:
            blk.set_trust_radius(radius)
            blk.reset_elastic_values()

    def updateSurrogateModel(self, restoration=False):
        """move expansion point to accepted trial point, after a restoration step
        or a step larger than curvature_reset_step quadratic curvature is reset
        instead of updated, as a quasi-Newton update over such a step is not
        representative of local curvature"""
        for blk in self.blocks:
            w, outputs, jacobian = self.trial_truth[blk]
            reset = restoration or (
                blk.relative_step(w, blk.expansion_point)
                > self.config.curvature_reset_step
            )
            if reset:
                blk.reset_curvature()
            blk.set_expansion_point(w, outputs, jacobian, update_curvature=not reset)
            self.accepted_truth[blk] = (w, outputs, jacobian)

    def reanchorSurrogateModel(self):
        """move expansion point to rejected trial point (reaktoro was evaluated there),
        accepted iterate is not changed, curvature is reset"""
        for blk in self.blocks:
            if blk not in self.trial_truth:
                continue
            w, outputs, jacobian = self.trial_truth[blk]
            blk.reset_curvature()
            blk.set_expansion_point(w, outputs, jacobian, update_curvature=False)
        self.stats["reanchor_steps"] += 1

    def criticality_measure(self):
        """first order criticality measure chi at current (accepted) iterate, from the
        criticality problem of Eason & Biegler (2018), Eq. 5 in Hameed et al. (2026):

            chi = | min_v  grad f(x)' v |
                  s.t. grad h(x)' v = 0              (equalities incl. surrogates)
                       g(x) + grad g(x)' v <= 0      (inequalities and bounds)
                       ||v||_inf <= 1                (in scaled variables)

        Surrogates are expanded at the current iterate with exact reaktoro jacobian
        (first order consistent), so chi is criticality of the gray box problem. It is
        small at a first order critical point, also for flat (non unique) optima where
        steps do not vanish. Elastic trust region components are excluded. Returns
        None if it can not be computed."""
        from pyomo.contrib.pynumero.interfaces.pyomo_nlp import PyomoNLP
        import scipy.sparse as sps
        from scipy.optimize import linprog

        fixed, deactivated = [], []
        for blk in self.blocks:
            names = blk._elastic_names
            for base in (
                "tr_step",
                "tr_gap_pos",
                "tr_gap_neg",
                "tr_model_slack_pos",
                "tr_model_slack_neg",
            ):
                for v in blk.component(names[base]).values():
                    if not v.fixed:
                        v.fix()
                        fixed.append(v)
            con = blk.component(names["tr_elastic_eq"])
            if con.active:
                con.deactivate()
                deactivated.append(con)
        try:
            nlp = PyomoNLP(self.model)
            x = nlp.get_primals()
            pvars = nlp.get_pyomo_variables()
            sx = np.array(
                [iscale.get_scaling_factor(v, default=1) for v in pvars], dtype=float
            )
            sx[~np.isfinite(sx) | (sx <= 0)] = 1
            sobj = iscale.get_scaling_factor(self._objective_component, default=1)
            # direction in scaled variables u = sx * v
            inv = sps.diags(1 / sx)
            c = nlp.evaluate_grad_objective() / sx * sobj
            a_eq = b_eq = None
            if nlp.n_eq_constraints() > 0:
                a_eq = (nlp.evaluate_jacobian_eq().tocsr() @ inv).tocsr()
                ceq = np.array(
                    [
                        iscale.get_scaling_factor(cn, default=1)
                        for cn in nlp.get_pyomo_equality_constraints()
                    ],
                    dtype=float,
                )
                ceq[~np.isfinite(ceq) | (ceq <= 0)] = 1
                a_eq = (sps.diags(ceq) @ a_eq).tocsr()
                b_eq = np.zeros(a_eq.shape[0])
            a_ub = b_ub = None
            if nlp.n_ineq_constraints() > 0:
                jin = (nlp.evaluate_jacobian_ineq().tocsr() @ inv).tocsr()
                g = nlp.evaluate_ineq_constraints()
                lo = nlp.ineq_lb() - g
                hi = nlp.ineq_ub() - g
                # current point is always feasible for the linearization
                lo = np.minimum(lo, 0)
                hi = np.maximum(hi, 0)
                rows, rhs = [], []
                up = np.isfinite(hi)
                if up.any():
                    rows.append(jin[up])
                    rhs.append(hi[up])
                dn = np.isfinite(lo)
                if dn.any():
                    rows.append(-jin[dn])
                    rhs.append(-lo[dn])
                if rows:
                    a_ub = sps.vstack(rows).tocsr()
                    b_ub = np.concatenate(rhs)
            lb = np.maximum(-1.0, np.minimum((nlp.primals_lb() - x) * sx, 0))
            ub = np.minimum(1.0, np.maximum((nlp.primals_ub() - x) * sx, 0))
            res = linprog(
                c,
                A_ub=a_ub,
                b_ub=b_ub,
                A_eq=a_eq,
                b_eq=b_eq,
                bounds=np.column_stack([lb, ub]),
                method="highs",
            )
            if not res.success:
                _log.debug(f"Trust region criticality problem failed: {res.message}")
                return None
            return float(abs(res.fun))
        except Exception as e:  # criticality is optional, never fail the solve
            _log.debug(f"Trust region criticality measure failed: {e}")
            return None
        finally:
            for v in fixed:
                v.unfix()
            for con in deactivated:
                con.activate()

    def getCurrentModelState(self):
        return [v.value for v in self._variables]

    def rejectStep(self):
        for v, val in zip(self._variables, self.previous_model_state):
            v.set_value(val, skip_validation=True)
        if self.model_slack_enabled:
            self.set_model_slack(True)  # back to zero slack

    ####################################################################################
    # model slack (elastic surrogate equations)
    @property
    def model_slack_enabled(self):
        return any(blk.model_slack_enabled for blk in self.blocks)

    def set_model_slack(self, enable):
        for blk in self.blocks:
            blk.enable_model_slack(enable)

    def model_slack(self):
        return float(sum(blk.model_slack() for blk in self.blocks))

    def input_elastic_gap(self):
        """trust region gap of inputs (elastic gap without model slack and output
        trust region gap)"""
        return float(
            sum(
                blk.elastic_gap() - blk.model_slack() - blk.output_trust_region_gap()
                for blk in self.blocks
            )
        )

    def model_slack_weight(self):
        """current model slack weight (same on all blocks)"""
        weights = [blk.model_slack_weight() for blk in self.blocks]
        weights = [w for w in weights if w is not None]
        return max(weights) if weights else None

    def increase_model_slack_weight(self):
        """multiply model slack weight by model_slack_weight_increase (up to
        model_slack_weight_max), returns True if weight changed"""
        weight = self.model_slack_weight()
        if weight is None:
            return False
        new = min(
            weight * self.config.model_slack_weight_increase,
            self.config.model_slack_weight_max,
        )
        if new <= weight:
            return False
        for blk in self.blocks:
            blk.set_model_slack_weight(new)
        self.stats["model_slack_weight_increases"] += 1
        _log.debug(f"Trust region model slack stalled, weight {weight} -> {new}")
        return True

    def _inner_options(self):
        """warm start options for inner solves after first one, only if not set by user"""
        if self.inner_solves == 0:
            return {}
        user = getattr(self.inner_solver, "options", {}) or {}
        user_kwds = self.solve_kwds.get("options", {}) or {}
        return {
            k: v
            for k, v in self.config.warm_start_options.items()
            if k not in user and k not in user_kwds
        }

    def _inner_solve(self):
        kwds = dict(self.solve_kwds)
        options = dict(kwds.pop("options", {}) or {})
        options.update(self._inner_options())
        if options:
            kwds["options"] = options
        self._last_iteration_count = None
        log_file = None
        if not _is_cyipopt(self.inner_solver):
            # ipopt (executable) does not return iteration count, read it from log
            if "logfile" not in kwds:
                fd, log_file = tempfile.mkstemp(prefix="reaktoro_trf_", suffix=".log")
                os.close(fd)
                kwds["logfile"] = log_file
        elif "intermediate_callback" not in kwds:

            def _count(
                nlp,
                alg_mod,
                iter_count,
                obj_value,
                inf_pr,
                inf_du,
                mu,
                d_norm,
                regularization_size,
                alpha_du,
                alpha_pr,
                ls_trials,
            ):
                self._last_iteration_count = iter_count
                return True

            kwds["intermediate_callback"] = _count
        self.inner_solves += 1
        t0 = time.time()
        message = None
        # status of non optimal solves is shown in iteration log, pyomo warning on
        # loading a non optimal solution is not needed then
        pyomo_core_log = logging.getLogger("pyomo.core")
        pyomo_core_level = pyomo_core_log.level
        if self.verbose:
            pyomo_core_log.setLevel(logging.ERROR)
        try:
            results = self.inner_solver.solve(self.model, tee=self.inner_tee, **kwds)
            ok = check_optimal_termination(results)
            status = str(results.solver.termination_condition)
            if not ok:
                message = str(getattr(results.solver, "message", "") or "")
        except Exception as e:  # solver errors count as failed inner solve
            # shown in status column (and message below row) of iteration log when verbose
            log = _log.debug if self.verbose else _log.warning
            log(f"Trust region inner solve failed: {type(e).__name__}: {e}")
            ok = False
            status = f"error: {type(e).__name__}"
            message = f"{type(e).__name__}: {e}"
        finally:
            pyomo_core_log.setLevel(pyomo_core_level)
            if "logfile" in kwds:
                self._last_iteration_count = _read_ipopt_iterations(kwds["logfile"])
                if not ok:
                    exit_line = _read_ipopt_exit(kwds["logfile"])
                    if exit_line:
                        message = (
                            exit_line if not message else f"{message} ({exit_line})"
                        )
            if log_file is not None:
                try:
                    os.remove(log_file)
                except OSError:
                    pass
        self.stats["inner_time"].append(time.time() - t0)
        self.stats["inner_iterations"].append(self._last_iteration_count)
        self.stats["inner_status"].append(status)
        self.stats["inner_message"].append(message)
        return ok

    def _retry_inner_solve(self, label):
        """re-solve subproblem from start of iteration, stats of all inner solves of
        one outer iteration are merged"""
        self.rejectStep()
        ok = self._inner_solve()
        it = self.stats["inner_iterations"]
        first, second = it[-2], it.pop()
        it[-1] = (
            None if first is None and second is None else (first or 0) + (second or 0)
        )
        t = self.stats["inner_time"]
        second_time = t.pop()
        t[-1] += second_time
        st = self.stats["inner_status"]
        second_status = st.pop()
        st[-1] = f"{st[-1]} -> {second_status} ({label})"
        msg = self.stats["inner_message"]
        second_msg = msg.pop()
        msgs = [m for m in (msg[-1], second_msg) if m]
        msg[-1] = " | ".join(msgs) if msgs else None
        return ok

    def solveModel(self):
        """solve trust region subproblem, returns (objective, step norm, feasibility),
        feasibility is inf if the inner solve or reaktoro failed"""
        self.previous_model_state = self.getCurrentModelState()
        radius = self._current_radius
        ok = self._inner_solve()
        if not ok and self.config.model_slack and not self.model_slack_enabled:
            # subproblem is infeasible for any inputs (e.g. surrogate can not reach a
            # fixed spec far from the expansion point because an input is at its
            # bound), retry with elastic slack on surrogate equations, the step is
            # then a restoration step towards the spec and reaktoro re-linearizes
            _log.debug("Trust region inner solve failed, enabling model slack")
            self.set_model_slack(True)
            self.stats["model_slack_enabled"] += 1
            ok = self._retry_inner_solve("model slack")
        failures = 0
        thetas = []
        truth_time = 0.0
        self.stats["model_slack_on"].append(self.model_slack_enabled)
        # criticality of accepted iterate, set by main loop after acceptance
        self.stats["criticality"].append(None)
        if not ok:
            self.consecutive_failed_inner_solves += 1
            self.stats["truth_time"].append(truth_time)
            self.stats["reaktoro_failures"].append(failures)
            self.stats["theta_per_block"].append([np.inf] * len(self.blocks))
            self.stats["elastic_gap"].append(np.nan)
            self.stats["elastic_penalty"].append(value(self._rho))
            self.stats["model_slack"].append(np.nan)
            return self.objective_value(), radius, np.inf
        self.consecutive_failed_inner_solves = 0
        step_norm = 0.0
        t0 = time.time()
        # forced step (inputs pushed outside trust region by flowsheet, e.g. fixed spec
        # on a reaktoro input changed between solves), its size does not shrink with
        # the radius, so if reaktoro fails at the trial point a point part way along
        # the step is used to re-anchor the surrogate (continuation towards the forced
        # point over re-anchor steps)
        forced = (
            self.config.reanchor_forced_steps
            and float(sum(blk.elastic_gap() for blk in self.blocks))
            > self.config.step_size_termination
        )
        self.partial_reanchor = False
        for blk in self.blocks:
            # trial point is clipped to input bounds (inner solver round off), so
            # reaktoro, expansion point and step use the same inputs
            w = blk.clip_to_bounds(blk.input_values())
            step_norm = max(step_norm, blk.relative_step(w, blk.expansion_point))
            try:
                outputs, jacobian = self._evaluate_truth(blk, w)
                self.trial_truth[blk] = (w, outputs, jacobian)
                thetas.append(self._theta(blk, outputs))
            except _TRUTH_ERRORS as e:
                # no stale trial point from an earlier iteration for re-anchoring
                self.trial_truth.pop(blk, None)
                failures += 1
                self.total_reaktoro_failures += 1
                thetas.append(np.inf)
                # shown in reaktoro failure column of iteration log when verbose
                log = _log.debug if self.verbose else _log.warning
                log(
                    f"Reaktoro failed at trust region trial point ({type(e).__name__}), step will be rejected"
                )
                # put reaktoro back at accepted state, so next solve starts from good state
                w_ok = self.accepted_truth[blk][0]
                try:
                    self._evaluate_truth(blk, w_ok)
                except _TRUTH_ERRORS:
                    _log.warning("Reaktoro failed to re-solve at last accepted point")
                if forced:
                    w_e = blk.expansion_point
                    for alpha in self.config.forced_step_fractions:
                        w_a = blk.clip_to_bounds(w_e + alpha * (w - w_e))
                        try:
                            outputs, jacobian = self._evaluate_truth(blk, w_a)
                        except _TRUTH_ERRORS:
                            try:
                                self._evaluate_truth(blk, w_ok)
                            except _TRUTH_ERRORS:
                                pass
                            continue
                        self.trial_truth[blk] = (w_a, outputs, jacobian)
                        self.partial_reanchor = True
                        self.stats["partial_reanchors"] += 1
                        _log.debug(
                            f"Reaktoro solved {alpha} of forced step, re-anchoring there"
                        )
                        break
        truth_time = time.time() - t0
        self.stats["truth_time"].append(truth_time)
        self.stats["reaktoro_failures"].append(failures)
        self.stats["theta_per_block"].append(thetas)
        gap = float(sum(blk.elastic_gap() for blk in self.blocks))
        self.stats["elastic_gap"].append(gap)
        self.stats["elastic_penalty"].append(value(self._rho))
        self.stats["model_slack"].append(self.model_slack())
        theta = float(np.sum(thetas))
        return self.objective_value(), step_norm, theta

    def after_accepted_step(self):
        """adaptive elastic penalty, model slack is fixed at zero again once it is not
        needed"""
        if (
            self.model_slack_enabled
            and self.model_slack() <= self.config.model_slack_termination
        ):
            _log.debug("Trust region model slack no longer needed, disabling")
            self.set_model_slack(False)
        if self.config.elastic_penalty_mode != ElasticPenaltyModes.adaptive:
            return
        gap = self.stats["elastic_gap"][-1]
        if gap is None or not np.isfinite(gap):
            return
        previous = self._last_accepted_gap
        self._last_accepted_gap = gap
        # forced moves (e.g. a fixed variable changed between solves) need elastic
        # steps for a few iterations, only increase penalty if gap is not decreasing
        if gap > self.config.step_size_termination and (
            previous is None or gap >= previous
        ):
            rho = min(
                value(self._rho) * self.config.elastic_penalty_increase,
                self.config.elastic_penalty_max,
            )
            self._rho.set_value(rho)


def trust_region_method(interface, config):
    """main trust region filter loop, copy of pyomo.contrib.trustregion.TRF.trust_region_method
    (see module doc for changes), returns (termination condition, message, logger)"""
    TRFLogger = IterationLogger()
    TRFilter = Filter()
    _print_settings(interface)

    rebuildSM = False
    obj_val, feasibility = interface.initializeProblem()
    use_funnel = config.globalization_strategy == "funnel"
    funnel = None
    if use_funnel:
        funnel = Funnel(
            phi_init=max(feasibility, config.funnel_param_phi_init),
            f_best_init=obj_val,
            phi_min=config.funnel_param_phi_min,
            kappa_f=config.funnel_param_kappa_f,
            kappa_r=config.funnel_param_kappa_r,
            alpha=config.funnel_param_alpha,
            beta=config.funnel_param_beta,
            mu_s=config.funnel_param_mu_s,
            eta=config.funnel_param_eta,
        )
    feasibility_k = feasibility
    obj_val_k = obj_val
    # changed: inf, so that at least one subproblem is solved
    step_norm_k = np.inf
    trust_radius = config.trust_radius
    subopt_flag = False
    # elastic gap at current iterate (gap of last accepted trial point)
    current_gap = np.inf
    last_step_restoration = False
    consecutive_reanchors = 0
    # model slack of previous trial point, for model slack weight increase
    previous_slack = None
    iteration = 0
    termination = TerminationCondition.maxIterations
    message = "maximum iterations reached"
    # criticality measure chi of current iterate (None if not computed)
    criticality = None

    TRFLogger.newIteration(iteration, feasibility_k, obj_val_k, trust_radius, 0)
    TRFLogger.logIteration()
    _print_header(interface)
    _print_iteration(TRFLogger.iterrecord, interface, initial=True)
    while iteration < config.maximum_iterations:
        iteration += 1

        # Check termination conditions
        # changed: model slack has to be zero (surrogate equations exact)
        if (
            (feasibility_k <= config.feasibility_termination)
            and (step_norm_k <= config.step_size_termination)
            and (interface.model_slack() <= config.model_slack_termination)
        ):
            termination = TerminationCondition.optimal
            message = "optimal solution found"
            break
        # changed: first order criticality test (Eason & Biegler 2018, Hameed et al.
        # 2026 algorithm A0 step 3a), terminates at flat (non unique) optima where steps
        # do not vanish; surrogates are first order consistent (exact jacobian), so no
        # sampling region condition is needed
        if (
            criticality is not None
            and config.criticality_termination is not None
            and criticality <= config.criticality_termination
            and feasibility_k <= config.feasibility_termination
            and interface.model_slack() <= config.model_slack_termination
        ):
            termination = TerminationCondition.optimal
            message = "optimal solution found (criticality)"
            break

        if (trust_radius <= config.minimum_radius) and (
            abs(feasibility_k - feasibility) < config.feasibility_termination
        ):
            if subopt_flag:
                if not interface.verbose:
                    _log.warning("Trust region: insufficient progress")
                termination = TerminationCondition.other
                message = "insufficient progress, trust radius at minimum"
                break
            else:
                subopt_flag = True
        else:
            subopt_flag = False

        if (
            interface.consecutive_failed_inner_solves
            > config.maximum_failed_inner_solves
        ):
            termination = TerminationCondition.other
            message = "maximum number of failed inner solves exceeded"
            break

        # changed: surrogate is rebuilt before trust region bounds (bounds depend on it)
        if rebuildSM:
            interface.updateSurrogateModel(restoration=last_step_restoration)
        interface._current_radius = trust_radius
        interface.updateDecisionVariableBounds(trust_radius)

        # Solve the Trust Region Subproblem (TRSP)
        obj_val_k, step_norm_k, feasibility_k = interface.solveModel()

        TRFLogger.newIteration(
            iteration, feasibility_k, obj_val_k, trust_radius, step_norm_k
        )

        TRFLogger.iterrecord.restoration = False
        gap_k = interface.stats["elastic_gap"][-1]
        # changed: model slack weight increase. Slack cheaper than the trust region gap
        # (weight < 1) can stall the method: consistency needs inputs outside the trust
        # region, the subproblem keeps buying slack, rejected steps shrink the radius
        # and slack never reaches model_slack_termination. Slack that did not decrease
        # between trial points gets more expensive (applies to the next subproblem).
        # Only when slack is the only thing blocking termination (trial point
        # feasible, inputs within the trust region), before that slack is meant to
        # absorb spec violations (e.g. steep titration curve) and an expensive slack
        # makes free inputs jump with the forced ones
        slack_k = interface.model_slack()
        if (
            np.isfinite(feasibility_k)
            and feasibility_k <= config.feasibility_termination
            and slack_k > config.model_slack_termination
            and interface.input_elastic_gap() <= config.step_size_termination
            and previous_slack is not None
            and slack_k >= 0.9 * previous_slack
        ):
            interface.increase_model_slack_weight()
        previous_slack = slack_k if np.isfinite(feasibility_k) else previous_slack
        # changed: a trial point that satisfies the termination test is not rejected,
        # otherwise noise in theta below reaktoro tolerance (e.g. 4e-11 -> 1e-10) gets
        # converged points rejected by the filter until the radius reaches its minimum
        converged_k = (
            np.isfinite(feasibility_k)
            and feasibility_k <= config.feasibility_termination
            and step_norm_k <= config.step_size_termination
            and interface.model_slack() <= config.model_slack_termination
        )
        # step type: "f", "theta" or "reject"
        if not np.isfinite(feasibility_k):
            step_type = "reject"
        elif use_funnel:
            # funnel globalization (pyomo >= 6.10.1, Hameed et al. 2026)
            if converged_k:
                step_type = "theta"
            else:
                delta = (
                    config.trust_radius
                    if config.funnel_armijo_radius == "initial"
                    else trust_radius
                )
                status = funnel.classify_step(
                    feasibility, feasibility_k, obj_val, obj_val_k, delta
                )
                step_type = "theta" if status == "theta-relax" else status
        else:
            # Check filter acceptance
            filterElement = FilterElement(obj_val_k, feasibility_k)
            # changed: trial point must also be acceptable to the current iterate
            # (Fletcher-Leyffer), otherwise an objective decrease starting from a
            # feasible point is accepted as an f-step no matter how much feasibility
            # degrades. Trial points that are nearly feasible (theta <=
            # minimum_feasibility, where f-steps are allowed) are not checked,
            # otherwise steps near the optimum, where objective decrease is small
            # compared to theta, are all rejected
            acceptable_to_current = (
                (feasibility_k <= config.minimum_feasibility)
                or (
                    feasibility_k <= (1 - config.param_filter_gamma_theta) * feasibility
                )
                or (obj_val_k <= obj_val - config.param_filter_gamma_f * feasibility_k)
            )
            if not converged_k and (
                not acceptable_to_current
                or not TRFilter.isAcceptable(filterElement, config.maximum_feasibility)
            ):
                step_type = "reject"
            elif (obj_val - obj_val_k) >= (
                config.switch_condition_kappa_theta
                * pow(feasibility, config.switch_condition_gamma_s)
            ) and (feasibility <= config.minimum_feasibility):
                step_type = "f"
            else:
                step_type = "theta"

        if step_type == "reject":
            # changed: restoration step. If the subproblem needed elastic slack, the
            # flowsheet forces reaktoro inputs outside of the trust region (e.g. a
            # fixed variable changed between solves). Rejecting such a step repeats the
            # same subproblem forever, instead accept it as long as the elastic gap
            # decreases, move the surrogate to the trial point and reset the filter
            # (or widen the funnel).
            if (
                np.isfinite(feasibility_k)
                and gap_k is not None
                and np.isfinite(gap_k)
                and gap_k > config.step_size_termination
                and gap_k < current_gap
            ):
                last_step_restoration = True
                TRFLogger.iterrecord.restoration = True
                TRFLogger.iterrecord.thetaStep = True
                if use_funnel:
                    funnel.phi = max(funnel.phi, feasibility_k)
                    funnel.f_best = obj_val_k
                else:
                    TRFilter = Filter()
                # restoration step that improved feasibility and was limited by the
                # radius, expand radius (otherwise slack is reduced by a small
                # fraction per iteration, radius is never increased on this path)
                if (
                    feasibility_k < feasibility
                    or feasibility_k <= config.minimum_feasibility
                ) and step_norm_k >= 0.5 * trust_radius:
                    trust_radius = min(
                        config.maximum_radius,
                        config.radius_update_param_gamma_e * trust_radius,
                    )
                TRFLogger.updateIteration(trustRadius=trust_radius)
                rebuildSM = True
                criticality = None
                consecutive_reanchors = 0
                current_gap = gap_k
                feasibility = feasibility_k
                obj_val = obj_val_k
                interface.after_accepted_step()
                TRFLogger.logIteration()
                _print_iteration(TRFLogger.iterrecord, interface)
                continue
            # Reject the step
            TRFLogger.iterrecord.rejected = True
            # changed: re-anchor step. A rejected step that needed elastic slack was
            # forced away from the expansion point (fixed variable changed, or spec on
            # an output that is an input of a downstream block), so its size does not
            # depend on the radius and the same subproblem is solved again after
            # rejection. Reaktoro was evaluated at the trial point, so the surrogate is
            # moved there (model improvement, iterate is not changed) and the next
            # subproblem is a correction from the forced point
            # (if reaktoro failed at a forced trial point, re-anchor at a point part
            # way along the forced step where it solved, see solveModel)
            reanchor = (
                config.reanchor_forced_steps
                and (np.isfinite(feasibility_k) or interface.partial_reanchor)
                and gap_k is not None
                and np.isfinite(gap_k)
                and gap_k > config.step_size_termination
                and consecutive_reanchors < config.maximum_reanchor_steps
            )
            if reanchor:
                consecutive_reanchors += 1
                TRFLogger.iterrecord.reanchor = True
                interface.reanchorSurrogateModel()
            else:
                # changed: with elastic slack the step can be larger than the radius
                trust_radius = max(
                    config.minimum_radius,
                    min(step_norm_k, trust_radius) * config.radius_update_param_gamma_c,
                )
            rebuildSM = False
            interface.rejectStep()
            # changed: rejected step keeps last accepted values for termination test
            feasibility_k = feasibility
            obj_val_k = obj_val
            step_norm_k = np.inf
            TRFLogger.logIteration()
            _print_iteration(TRFLogger.iterrecord, interface)
            continue

        if step_type == "f":
            TRFLogger.iterrecord.fStep = True
            if use_funnel:
                funnel.accept_f(feasibility_k, obj_val_k)
            trust_radius = min(
                max(step_norm_k * config.radius_update_param_gamma_e, trust_radius),
                config.maximum_radius,
            )
        else:
            TRFLogger.iterrecord.thetaStep = True
            if use_funnel:
                funnel.accept_theta(feasibility_k)
            else:
                filterElement = FilterElement(
                    obj_val_k - config.param_filter_gamma_f * feasibility_k,
                    (1 - config.param_filter_gamma_theta) * feasibility_k,
                )
                TRFilter.addToFilter(filterElement)
            rho_k = (
                feasibility - feasibility_k + config.feasibility_termination
            ) / max(feasibility, config.feasibility_termination)
            if (rho_k < config.ratio_test_param_eta_1) or (
                feasibility > config.minimum_feasibility
            ):
                trust_radius = max(
                    config.minimum_radius,
                    (config.radius_update_param_gamma_c * step_norm_k),
                )
            elif rho_k >= config.ratio_test_param_eta_2:
                trust_radius = min(
                    config.maximum_radius,
                    max(
                        trust_radius, (config.radius_update_param_gamma_e * step_norm_k)
                    ),
                )

        TRFLogger.updateIteration(trustRadius=trust_radius)
        rebuildSM = True
        consecutive_reanchors = 0
        current_gap = gap_k if gap_k is not None and np.isfinite(gap_k) else np.inf
        last_step_restoration = False
        feasibility = feasibility_k
        obj_val = obj_val_k
        interface.after_accepted_step()
        criticality = None
        if (
            config.criticality_termination is not None
            and feasibility_k <= config.feasibility_termination
            and interface.model_slack() <= config.model_slack_termination
        ):
            # surrogates are expanded at the new iterate now (instead of before next
            # subproblem), criticality needs exact jacobian at the iterate
            interface.updateSurrogateModel(restoration=False)
            rebuildSM = False
            criticality = interface.criticality_measure()
            interface.stats["criticality"][-1] = criticality
        TRFLogger.logIteration()
        _print_iteration(TRFLogger.iterrecord, interface)

    if termination == TerminationCondition.maxIterations and not interface.verbose:
        _log.warning(
            "Trust region: maximum iterations reached: {}".format(
                config.maximum_iterations
            )
        )
    if interface.verbose:
        print(f"Trust region: {message}")
    return termination, message, TRFLogger


# trust region options shown by _print_settings, (group, option names); options of
# globalization strategy that is not used are not shown
_SETTINGS_GROUPS = (
    (
        "Globalization",
        (
            "globalization_strategy",
            "switch_condition_kappa_theta",
            "switch_condition_gamma_s",
            "ratio_test_param_eta_1",
            "ratio_test_param_eta_2",
        ),
    ),
    ("Filter", ("param_filter_gamma_theta", "param_filter_gamma_f")),
    (
        "Funnel",
        (
            "funnel_param_phi_init",
            "funnel_param_phi_min",
            "funnel_param_kappa_f",
            "funnel_param_kappa_r",
            "funnel_param_eta",
            "funnel_param_alpha",
            "funnel_param_beta",
            "funnel_param_mu_s",
            "funnel_armijo_radius",
        ),
    ),
    (
        "Trust radius",
        (
            "trust_radius",
            "minimum_radius",
            "maximum_radius",
            "radius_update_param_gamma_c",
            "radius_update_param_gamma_e",
            "log_input_step",
            "output_trust_region",
        ),
    ),
    (
        "Termination",
        (
            "maximum_iterations",
            "feasibility_termination",
            "step_size_termination",
            "model_slack_termination",
            "criticality_termination",
            "minimum_feasibility",
            "maximum_feasibility",
            "maximum_failed_inner_solves",
        ),
    ),
    (
        "Trust region formulation",
        (
            "trust_region_formulation",
            "elastic_penalty_mode",
            "elastic_penalty",
            "elastic_penalty_increase",
            "elastic_penalty_max",
            "model_slack",
            "model_slack_weight",
            "model_slack_weight_increase",
            "model_slack_weight_max",
            "reanchor_forced_steps",
            "forced_step_fractions",
            "input_zero_floor",
            "input_zero_floor_type",
            "input_zero_floor_jacobian_limit",
            "maximum_reanchor_steps",
        ),
    ),
    (
        "Surrogate",
        (
            "surrogate",
            "surrogate_constraint_scaling",
            "keep_surrogate_curvature",
            "curvature_reset_step",
        ),
    ),
    (
        "Inner solver",
        (
            "inner_solver",
            "inner_solver_options",
            "warm_start_options",
            "ipopt_tee",
            "verbose",
        ),
    ),
)


def _print_settings(interface):
    """print problem size and trust region settings before iteration log (similar to
    ipopt option list), options changed from default are marked with *"""
    if not interface.verbose:
        return
    config = interface.config
    defaults = TrustRegionOptions().get_dict()()
    strategy = config.globalization_strategy
    line = "*" * 78
    print(line)
    print("Reaktoro trust region method")
    print(line)
    n_in = sum(len(blk._input_names) for blk in interface.blocks)
    n_out = sum(len(blk._output_names) for blk in interface.blocks)
    print(
        f"Surrogate blocks: {len(interface.blocks)}, "
        f"reaktoro inputs: {n_in}, reaktoro outputs: {n_out}"
    )
    for blk in interface.blocks:
        print(
            f"    {blk.name}: {blk.surrogate_type} surrogate "
            f"(hessian {blk.hessian_type}), {len(blk._input_names)} inputs, "
            f"{len(blk._output_names)} outputs"
        )
    solver = interface.inner_solver
    name = getattr(solver, "name", type(solver).__name__)
    options = dict(getattr(solver, "options", {}) or {})
    options.update(interface.solve_kwds.get("options", {}) or {})
    print(f"Inner solver: {name}")
    if options:
        width = max(len(str(k)) for k in options)
        for k in sorted(options):
            print(f"    {str(k):<{width}} = {options[k]}")
    print("Trust region options (* changed from default):")
    width = max(len(k) for _, keys in _SETTINGS_GROUPS for k in keys)
    for group, keys in _SETTINGS_GROUPS:
        if group == "Filter" and strategy != "filter":
            continue
        if group == "Funnel" and strategy != "funnel":
            continue
        print(f"  {group}")
        for key in keys:
            if key not in config:
                continue
            val = config[key]
            mark = "*" if key in defaults and val != defaults[key] else " "
            print(f"  {mark} {key:<{width}} = {val}")
    grouped = {k for _, keys in _SETTINGS_GROUPS for k in keys}
    other = [k for k in config if k not in grouped]
    if other:
        print("  Other")
        for key in other:
            val = config[key]
            mark = "*" if key in defaults and val != defaults[key] else " "
            print(f"  {mark} {key:<{width}} = {val}")
    print(line)


# short inner solver termination status for iteration log
_STATUS_CODES = {
    "optimal": "opt",
    "locallyOptimal": "opt",
    "globallyOptimal": "opt",
    "maxIterations": "maxit",
    "maxTimeLimit": "time",
    "maxEvaluations": "maxev",
    "infeasible": "infeas",
    "locallyInfeasible": "infeas",
    "unbounded": "unbnd",
    "internalSolverError": "err",
    "solverFailure": "err",
    "error": "err",
    "other": "other",
}


def _short_status(status):
    """short code of inner status, retries (e.g. model slack) are shown as
    first>retry, e.g. infeas>opt"""
    if status is None:
        return "-"
    parts = str(status).split(" (")[0].split(" -> ")
    codes = []
    for part in parts:
        part = part.strip()
        if part.startswith("error"):
            codes.append("err")
        else:
            codes.append(_STATUS_CODES.get(part, part[:6]))
    return ">".join(codes)


def _print_header(interface):
    if interface.verbose:
        print(
            f"{'iter':>5} {'theta':>11} {'objective':>13} {'radius':>9} {'step':>9} "
            f"{'gap':>9} {'penalty':>8} {'slack':>5} {'inner':>6} {'status':>12} "
            f"{'rktfail':>7} {'chi':>9} {'type':>5}"
        )


def _print_iteration(record, interface, initial=False):
    if not interface.verbose:
        return
    if initial:
        gap, rho, inner, slack, status, rkt, chi = "-", "-", "-", "-", "-", "-", "-"
    else:
        s = interface.stats
        gap = s["elastic_gap"][-1]
        gap = "nan" if gap is None or not np.isfinite(gap) else f"{gap:.2e}"
        rho = f"{s['elastic_penalty'][-1]:.1e}"
        inner = s["inner_iterations"][-1]
        inner = "-" if inner is None else str(inner)
        slack = "on" if s["model_slack_on"][-1] else "off"
        status = _short_status(s["inner_status"][-1])
        rkt = s["reaktoro_failures"][-1]
        rkt = "-" if rkt is None else str(rkt)
        chi = s["criticality"][-1]
        chi = "-" if chi is None else f"{chi:.2e}"
    if getattr(record, "reanchor", False):
        kind = "anch"
    elif record.rejected:
        kind = "rej"
    elif getattr(record, "restoration", False):
        kind = "rest"
    elif record.fStep:
        kind = "f"
    elif record.thetaStep:
        kind = "theta"
    else:
        kind = ""
    print(
        f"{record.iteration:>5} {record.feasibility:>11.4e} {record.objectiveValue:>13.6e} "
        f"{record.trustRadius:>9.2e} {record.stepNorm:>9.2e} {gap:>9} {rho:>8} "
        f"{slack:>5} {inner:>6} {status:>12} {rkt:>7} {chi:>9} {kind:>5}"
    )
    # inner solver messages only with ipopt_tee, status column shows outcome otherwise
    # (message is kept in stats and debug log)
    if not initial and interface.stats["inner_message"][-1]:
        message = f"inner solve: {interface.stats['inner_message'][-1]}"
        if getattr(interface, "inner_tee", False):
            print(f"{'':>6}{message}")
        else:
            _log.debug(message)


def _is_cyipopt(solver):
    solver = getattr(solver, "wrapped_solver", solver)
    return "cyipopt" in str(getattr(solver, "name", "")).lower()


def _read_ipopt_exit(log_file):
    """EXIT line of ipopt log (e.g. EXIT: Restoration Failed!), None if not found"""
    try:
        with open(log_file, "r", errors="ignore") as f:
            for line in f:
                if line.startswith("EXIT:"):
                    return line.strip()
    except OSError:
        pass
    return None


def _read_ipopt_iterations(log_file):
    """iteration count from ipopt log, None if not found"""
    try:
        with open(log_file, "r", errors="ignore") as f:
            for line in f:
                if line.startswith("Number of Iterations"):
                    return int(line.split(":")[-1])
    except (OSError, ValueError):
        pass
    return None


# options of the calling (gray box, cyipopt) solver that are not passed to the trust
# region inner solver, subproblems are algebraic (exact hessian) and use the default
# linear solver of the inner solver (ma27 in watertap ipopt)
_NOT_INHERITED_OPTIONS = (
    "linear_solver",
    "hessian_approximation",
    "print_user_options",
)
_NOT_INHERITED_PREFIXES = ("limited_memory_", "mumps_")


def get_trust_region_inner_solver(config, solver_options=None):
    """watertap solver (config.inner_solver, default ipopt-watertap) for trust region
    subproblems; solver_options (e.g. options of calling cyipopt solver) are applied,
    except gray box specific ones, then config.inner_solver_options"""
    from watertap_solvers import get_solver

    solver = get_solver(solver=config.inner_solver)
    for k, v in dict(solver_options or {}).items():
        if k in _NOT_INHERITED_OPTIONS or k.startswith(_NOT_INHERITED_PREFIXES):
            continue
        solver.options[k] = v
    for k, v in dict(config.inner_solver_options or {}).items():
        solver.options[k] = v
    return solver


class ReaktoroTrustRegionSolver:
    """Solves models with ReaktoroSurrogateBlocks with the trust region filter method.
    Subproblems are solved with inner_solver; if it is not given, a watertap solver is
    created for each solve (trust region option inner_solver, default ipopt-watertap,
    ma27) with solver_options (e.g. options of calling solver) and inner_solver_options.
    solve(model, tee=True) shows the trust region iteration log, inner solver output is
    shown with ipopt_tee=True (solve keyword or trust region option)"""

    def __init__(
        self, inner_solver=None, trust_region_options=None, solver_options=None
    ):
        self.inner_solver = inner_solver
        self.trust_region_options = trust_region_options
        self.solver_options = solver_options
        self.trust_region_stats = None

    def _get_config(self, blocks):
        if self.trust_region_options is not None:
            config = TrustRegionOptions().get_dict()()
            config.set_value(self.trust_region_options)
            return config
        configs = [blk.trust_region_options for blk in blocks]
        config = configs[0]
        for other in configs[1:]:
            if other.value() != config.value():
                _log.warning(
                    "Reaktoro blocks have different trust region options, using options of first block"
                )
                break
        return config

    def solve(self, model, tee=False, **kwds):
        blocks = find_surrogate_blocks(model)
        if not blocks:
            kwds.pop("ipopt_tee", None)
            if self.inner_solver is None:
                from watertap_solvers import get_solver

                return get_solver().solve(model, tee=tee, **kwds)
            return self.inner_solver.solve(model, tee=tee, **kwds)
        config = self._get_config(blocks)
        inner_solver = self.inner_solver
        if inner_solver is None:
            inner_solver = get_trust_region_inner_solver(config, self.solver_options)
        interface = ReaktoroTRInterface(
            model, blocks, inner_solver, config, tee=tee, solve_kwds=kwds
        )
        t0 = time.time()
        logger = None
        try:
            termination, message, logger = trust_region_method(interface, config)
        finally:
            interface.restore()
        stats = self._build_stats(
            interface, logger, termination, message, time.time() - t0
        )
        self.trust_region_stats = stats
        results = SolverResults()
        results.solver.name = "reaktoro-trust-region"
        results.solver.termination_condition = termination
        results.solver.status = (
            SolverStatus.ok
            if termination == TerminationCondition.optimal
            else SolverStatus.warning
        )
        results.solver.message = message
        results.solver.wallclock_time = stats["wall_time"]
        results.solver.trust_region = stats
        return results

    @staticmethod
    def _build_stats(interface, logger, termination, message, wall_time):
        iterations = []
        records = [] if logger is None else logger.iterations
        s = interface.stats
        for k, rec in enumerate(records):
            row = {
                "iteration": rec.iteration,
                "feasibility": rec.feasibility,
                "objective": rec.objectiveValue,
                "trust_radius": rec.trustRadius,
                "step_norm": rec.stepNorm,
                "f_step": rec.fStep,
                "theta_step": rec.thetaStep,
                "rejected": rec.rejected,
                "restoration": getattr(rec, "restoration", False),
            }
            if k > 0 and k - 1 < len(s["inner_status"]):
                j = k - 1
                row.update(
                    {
                        "feasibility_per_block": s["theta_per_block"][j],
                        "elastic_gap": s["elastic_gap"][j],
                        "elastic_penalty": s["elastic_penalty"][j],
                        "model_slack": s["model_slack"][j],
                        "model_slack_on": s["model_slack_on"][j],
                        "criticality": s["criticality"][j],
                        "inner_iterations": s["inner_iterations"][j],
                        "inner_status": s["inner_status"][j],
                        "inner_message": s["inner_message"][j],
                        "inner_time": s["inner_time"][j],
                        "truth_time": s["truth_time"][j],
                        "reaktoro_failures": s["reaktoro_failures"][j],
                    }
                )
            iterations.append(row)
        inner_iters = [i for i in s["inner_iterations"] if i is not None]
        return {
            "termination_condition": str(termination),
            "message": message,
            "outer_iterations": max(len(records) - 1, 0),
            "accepted_steps": sum(1 for r in records[1:] if not r.rejected),
            "rejected_steps": sum(1 for r in records[1:] if r.rejected),
            "inner_solves": interface.inner_solves,
            "inner_iterations_total": int(np.sum(inner_iters)) if inner_iters else None,
            "inner_iterations": list(s["inner_iterations"]),
            "reaktoro_solves": interface.total_reaktoro_solves,
            "reaktoro_failures": interface.total_reaktoro_failures,
            "model_slack_enabled": s["model_slack_enabled"],
            "reanchor_steps": s["reanchor_steps"],
            "partial_reanchors": s["partial_reanchors"],
            "model_slack_weight_increases": s["model_slack_weight_increases"],
            "globalization_strategy": interface.config.globalization_strategy,
            "inner_solver": str(getattr(interface.inner_solver, "name", "")),
            "wall_time": wall_time,
            "inner_time": float(np.sum(s["inner_time"])),
            "truth_time": float(np.sum(s["truth_time"])),
            "number_of_surrogate_blocks": len(interface.blocks),
            "iterations": iterations,
        }
