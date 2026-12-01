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

from pyomo.common.config import (
    ConfigValue,
    ConfigDict,
    In,
    IsInstance,
    NonNegativeFloat,
)
from pyomo.contrib.trustregion.TRF import _trf_config

__author__ = "Alexander V. Dudchenko"


class BackendTypes:
    """solve backends for reaktoro blocks"""

    graybox = "graybox"
    trust_region = "trust_region"
    all = (graybox, trust_region)


class SurrogateTypes:
    """surrogate models used by the trust region backend"""

    auto = "auto"  # chosen from hessian_options.hessian_type
    linear = "linear"
    quadratic = "quadratic"
    all = (auto, linear, quadratic)


class SurrogateConstraintScaling:
    """constraint scaling of surrogate equations (see surrogate_constraint_scaling)"""

    output = "output"
    relative = "relative"
    graybox = "graybox"
    all = (output, relative, graybox)


class TrustRegionFormulations:
    """how the trust region enters the subproblem"""

    soft = "soft"  # surrogate at actual inputs, step beyond radius is penalized
    trusted_point = "trusted_point"  # surrogate at w0 + h*s with |s| <= radius
    all = (soft, trusted_point)


class ElasticPenaltyModes:
    fixed = "fixed"
    adaptive = "adaptive"
    all = (fixed, adaptive)


# defaults that differ from pyomo.contrib.trustregion defaults
# (pyomo radius is unscaled on decision variables, ours is a relative step of the
# reaktoro inputs, see ReaktoroSurrogateBlock)
_TRF_DEFAULT_OVERRIDES = {
    "trust_radius": 0.5,
    "minimum_radius": 1e-8,
    "maximum_radius": 10.0,
    "maximum_iterations": 100,
    "feasibility_termination": 1e-7,
    "step_size_termination": 1e-6,
    "minimum_feasibility": 1e-3,
    "maximum_feasibility": 1e12,
    "verbose": False,
}


def backend_config_value():
    """ConfigValue for backend option (ReaktoroBlock and ReaktoroBlockManager)"""
    return ConfigValue(
        default=BackendTypes.graybox,
        domain=In(BackendTypes.all),
        description="Solve backend for reaktoro blocks",
        doc="""Defines how reaktoro is coupled to the pyomo model
        - graybox - reaktoro is a gray box model (ExternalGreyBoxBlock), ipopt calls reaktoro
          on every iteration and uses a quasi-Newton hessian approximation
        - trust_region - reaktoro is replaced by an algebraic surrogate (linear or quadratic
          taylor model) that is updated by a trust region filter method, ipopt solves
          the flowsheet with the surrogate, reaktoro is only evaluated at subproblem solutions.
          Solve with the solver returned by get_cyipopt_watertap_solver (or get_reaktoro_solver),
          which detects the surrogates and runs the trust region method.
        For blocks registered with ReaktoroBlockManager the manager's backend is used.
        """,
    )


class TrustRegionOptions:
    def __init__(self):
        pass

    def get_dict(self):
        # filter, radius and termination options of pyomo.contrib.trustregion
        CONFIG = _trf_config()
        for key in ("solver", "keepfiles", "tee"):
            # inner solver and tee are taken from solver calling the trust region method
            if key in CONFIG:
                del CONFIG[key]
        for key, value in _TRF_DEFAULT_OVERRIDES.items():
            CONFIG.get(key).set_default_value(value)
            CONFIG[key] = value
        # NOTE: trust_radius is the maximum relative step of reaktoro inputs
        # (amounts relative to their current value, pH, pE type inputs relative
        # to log_input_step)
        CONFIG.declare(
            "surrogate",
            ConfigValue(
                default=SurrogateTypes.auto,
                domain=In(SurrogateTypes.all),
                description="Surrogate model type",
                doc="""Surrogate of reaktoro outputs used in trust region subproblems
                - auto - quadratic for quasi-Newton hessian types (SR1, LBFGS, BFGS, ..),
                  linear for ZeroHessian, GaussNewton and no_hessian_estimation
                - linear - first order taylor model
                - quadratic - second order taylor model, curvature from hessian_options
                """,
            ),
        )
        CONFIG.declare(
            "surrogate_constraint_scaling",
            ConfigValue(
                default=SurrogateConstraintScaling.relative,
                domain=In(SurrogateConstraintScaling.all),
                description="Scaling of surrogate constraints",
                doc="""Constraint scaling factors of surrogate equations (output = surrogate),
                set at start of each trust region solve
                - output - scaling factor of output variable
                - relative - 1/max(|output|, 1/output scaling factor), residual relative
                  to output magnitude (same as feasibility theta)
                - graybox - same as gray box output constraints (jacobian_options
                  scaling), not recommended: with variable_oi_scaling_* types it is
                  dominated by the input with the largest scaling factor (e.g. a trace
                  species), so surrogate residuals become invisible to the inner solver
                """,
            ),
        )
        CONFIG.declare(
            "log_input_step",
            ConfigValue(
                default=1.0,
                domain=float,
                description="Step scale for pH, pOH, pE, Eh inputs",
                doc="""Inputs on log scale (pH, pOH, pE, Eh) can move by trust_radius*log_input_step
                per trust region iteration, all other inputs can move by trust_radius*|value|
                (or trust_radius/scaling factor for values near zero)""",
            ),
        )
        CONFIG.declare(
            "trust_region_formulation",
            ConfigValue(
                default=TrustRegionFormulations.soft,
                domain=In(TrustRegionFormulations.all),
                description="Trust region formulation in the subproblem",
                doc="""In both cases (inputs - w0)/h == s + ep - en, |s| <= radius, ep, en >= 0
                with penalty on ep + en
                - soft - surrogate is evaluated at the actual inputs, so the trust region is
                  an exact l1 penalty on the step beyond the radius. Surrogate outputs can
                  always follow the flowsheet (e.g. large forced input changes)
                - trusted_point - surrogate is evaluated at w0 + h*s, so it is never
                  extrapolated beyond the radius, but outputs it can reach shrink with
                  the radius, which can make the subproblem infeasible
                """,
            ),
        )
        CONFIG.declare(
            "elastic_penalty_mode",
            ConfigValue(
                default=ElasticPenaltyModes.adaptive,
                domain=In(ElasticPenaltyModes.all),
                description="Elastic penalty mode",
                doc="""Inputs are allowed to move outside of the trust region at a penalty
                (elastic trust region), so the subproblem is never infeasible because of the trust region
                - fixed - penalty stays at elastic_penalty
                - adaptive - penalty is increased by elastic_penalty_increase when
                  elastic gap after an accepted step did not decrease compared to the
                  previous accepted step, up to elastic_penalty_max
                """,
            ),
        )
        CONFIG.declare(
            "elastic_penalty",
            ConfigValue(
                default=1e2,
                domain=float,
                description="Elastic penalty (initial value for adaptive mode)",
                doc="Penalty on scaled (relative) step outside of trust region, in scaled objective units",
            ),
        )
        CONFIG.declare(
            "elastic_penalty_increase",
            ConfigValue(
                default=10.0,
                domain=float,
                description="Elastic penalty increase factor (adaptive mode)",
            ),
        )
        CONFIG.declare(
            "elastic_penalty_max",
            ConfigValue(
                default=1e6,
                domain=float,
                description="Maximum elastic penalty (adaptive mode)",
            ),
        )
        CONFIG.declare(
            "keep_surrogate_curvature",
            ConfigValue(
                default=False,
                domain=bool,
                description="Keep quadratic surrogate curvature between solves",
                doc="""If False, curvature of quadratic surrogate (and quasi-Newton history) is reset
                at start of every solve. If True it is kept as a warm start for next solve""",
            ),
        )
        CONFIG.declare(
            "curvature_reset_step",
            ConfigValue(
                default=1.0,
                domain=float,
                description="Reset quadratic surrogate curvature after large steps",
                doc="""If an accepted step is larger than this (max relative input step, same
                units as trust_radius), or is a restoration step, curvature of the quadratic
                surrogate is reset (surrogate becomes linear) instead of a quasi-Newton update""",
            ),
        )
        # verbose: print trust region iteration log even if solve is called with
        # tee=False (solve(model, tee=True) always prints it)
        CONFIG.declare(
            "inner_solver",
            ConfigValue(
                default="ipopt-watertap",
                domain=str,
                description="WaterTAP solver for trust region subproblems",
                doc="""Name of solver (watertap_solvers.get_solver) used for trust region
                subproblems, which are algebraic (no gray box), default is ipopt bundled
                with watertap (ma27 linear solver). Options of the solver that calls the
                trust region method (e.g. get_cyipopt_watertap_solver) are passed on,
                except gray box specific ones (linear_solver, hessian_approximation,
                limited_memory_*, mumps_*, print_user_options)""",
            ),
        )
        CONFIG.declare(
            "inner_solver_options",
            ConfigValue(
                default={},
                domain=dict,
                description="Options for trust region subproblem solver",
                doc="""Applied to inner solver after options of calling solver""",
            ),
        )
        CONFIG.declare(
            "ipopt_tee",
            ConfigValue(
                default=False,
                domain=bool,
                description="Show output of trust region subproblem solver",
                doc="""solve(model, tee=True) only shows trust region iteration log, this
                shows inner (ipopt) solver output of each subproblem, can also be passed
                as solve keyword (solve(model, tee=True, ipopt_tee=True))""",
            ),
        )
        CONFIG.declare(
            "warm_start_options",
            ConfigValue(
                default={"bound_push": 1e-8, "bound_frac": 1e-8},
                domain=dict,
                description="Ipopt options for inner solves after the first one",
                doc="""Applied to every inner solve after first one in a trust region solve,
                only if user did not set that option on the solver""",
            ),
        )
        CONFIG.declare(
            "criticality_termination",
            ConfigValue(
                default=1e-6,
                domain=lambda v: None if v is None else float(v),
                description="Criticality measure termination tolerance epsilon_chi",
                doc="""Trust region terminates optimal when feasibility (theta) is below
                feasibility_termination and first order criticality measure chi is below
                this tolerance (Eason & Biegler 2018, Hameed et al. 2026, criticality
                problem: chi = |min grad f'v| over linearized constraints, ||v||_inf <= 1
                in scaled variables, objective in scaled units). Complements the step
                size test, which does not terminate at flat (non unique) optima where
                steps do not vanish. Computed at accepted iterates (one LP each) once
                theta is below feasibility_termination. None disables it""",
            ),
        )
        CONFIG.declare(
            "maximum_failed_inner_solves",
            ConfigValue(
                default=10,
                domain=int,
                description="Maximum number of consecutive failed inner solves",
            ),
        )
        CONFIG.declare(
            "model_slack",
            ConfigValue(
                default=True,
                domain=bool,
                description="Elastic slack on surrogate equations after failed inner solve",
                doc="""If an inner solve fails (subproblem infeasible for any reaktoro inputs,
                e.g. a fixed spec far from the expansion point while an input is at its
                bound), it is retried with l1 penalized slack on surrogate equations (in
                units relative to output magnitude, same penalty as elastic trust region gap). Steps with
                slack are restoration steps, slack is fixed at zero again once it is not
                needed, and trust region can only terminate optimal with zero slack""",
            ),
        )
        CONFIG.declare(
            "forced_step_fractions",
            ConfigValue(
                default=[0.5, 0.25, 0.125],
                domain=list,
                description="Fractions of a forced step tried when reaktoro fails",
                doc="""If reaktoro fails at the trial point of a forced step (inputs pushed
                outside the trust region by the flowsheet, e.g. a fixed reaktoro input such
                as pH changed between solves), reaktoro is evaluated at these fractions of
                the step (in order) and the surrogate is re-anchored at the first point
                that solves (iterate is not changed, needs reanchor_forced_steps). The
                next subproblem is linearized closer to the forced point, repeated
                re-anchoring is a continuation along the forced step. Empty list disables
                it""",
            ),
        )
        CONFIG.declare(
            "output_trust_region",
            ConfigValue(
                default={},
                domain=dict,
                description="Trust region on surrogate outputs, {output type: step}",
                doc="""Bounds change of surrogate prediction of outputs of given type (e.g.
                {"pH": 1.0, "pE": 1.0}) in each subproblem,
                |surrogate(inputs) - y0| <= trust_radius * step (in output units). With
                the input trust region this is a trust region in the max norm of input
                step and predicted output change, so it shrinks with the radius and does
                not change convergence. Keeps steps that are small for inputs (e.g. trace
                amounts, steep titration) from moving pH/pE far beyond where the
                surrogate was built (and reaktoro into regions where it fails). A fixed
                spec on a bounded output beyond the bound is reached through model slack
                over several iterations (reaktoro re-linearized every step) instead of a
                forced step. Empty dict disables it""",
            ),
        )
        CONFIG.declare(
            "reanchor_forced_steps",
            ConfigValue(
                default=True,
                domain=bool,
                description="Move surrogate to rejected trial points of forced steps",
                doc="""A rejected step that needed elastic slack (reaktoro inputs forced
                away from the expansion point, e.g. a fixed variable changed between solves
                or a spec on an output that is an input of a downstream block) does not get
                smaller when the radius is reduced. If reaktoro succeeded at the trial point
                the surrogate is moved there (iterate is not changed) and the subproblem is
                solved again from the more accurate model""",
            ),
        )
        CONFIG.declare(
            "maximum_reanchor_steps",
            ConfigValue(
                default=5,
                domain=int,
                description="Maximum number of consecutive re-anchor steps",
            ),
        )
        CONFIG.declare(
            "model_slack_weight",
            ConfigValue(
                default=0.1,
                domain=float,
                description="Penalty weight of model slack relative to trust region gap",
                doc="""Model slack (relative output units) is penalized with
                model_slack_weight * elastic_penalty, trust region gap with elastic_penalty.
                With weight < 1 free inputs stay within the trust region and slack absorbs
                spec violations (e.g. steep titration curve, acid dose would jump), inputs
                forced by flowsheet equations still move""",
            ),
        )
        CONFIG.declare(
            "model_slack_weight_increase",
            ConfigValue(
                default=10.0,
                domain=float,
                description="Factor model slack weight is increased by when slack stalls",
                doc="""Slack cheaper than the trust region gap can stall the method: when
                consistency needs inputs outside the trust region the subproblem keeps
                buying slack, rejected steps shrink the radius and slack never reaches
                model_slack_termination (needed for termination). After an iteration where
                model slack is above model_slack_termination and did not decrease, the
                weight is multiplied by this factor (up to model_slack_weight_max), so
                slack eventually costs more than moving inputs. Weight is reset to
                model_slack_weight at the start of each solve. 1 disables it""",
            ),
        )
        CONFIG.declare(
            "model_slack_weight_max",
            ConfigValue(
                default=100.0,
                domain=float,
                description="Maximum model slack weight",
                doc="""Upper limit of model slack weight with model_slack_weight_increase,
                should be > 1 so slack can become more expensive than trust region gap""",
            ),
        )
        CONFIG.declare(
            "input_zero_floor",
            ConfigValue(
                default=0.0,
                domain=NonNegativeFloat,
                description="Floor (scaled units) for trace inputs sent to reaktoro",
                doc="""Non negative, non log inputs (species amounts etc.) are sent to
                reaktoro with a floor a = input_zero_floor / scaling factor of the input
                (see input_zero_floor_type). Elements removed by the flowsheet (e.g.
                complete precipitation) then never reach exactly 0 in reaktoro,
                reappearance of an element from 0 breaks the reaktoro warm start, and
                trace amounts give meaningless jacobian entries (e.g. dpH/dMn ~ 1e14).
                Same idea as species_amount_zero_offset for outputs. 0 (default)
                disables it. Off by default since reaktoro outputs are evaluated at the
                floored inputs: outputs proportional to a trace input are biased (e.g.
                Birnessite scaling tendency 1e3 instead of 6e-3 for Mn 1e-18 with a
                floor of 1.3e-12 mol)""",
            ),
        )
        CONFIG.declare(
            "input_zero_floor_type",
            ConfigValue(
                default="additive",
                domain=In(["additive", "clip", "adaptive"]),
                description="How input_zero_floor is applied",
                doc="""- additive: reaktoro gets w + a, jacobian is unchanged (no kink,
                bias of a on every input)
                - clip: reaktoro gets max(w, a), jacobian columns of inputs below a are
                zeroed. The kink at a breaks surrogate consistency when truth is steep just
                above a (e.g. acid pH vs trace alkalinity after softening)
                - adaptive: reaktoro gets w + a, jacobian column of an input below a is
                zeroed only if it is implausibly large (see
                input_zero_floor_jacobian_limit), meaningful steep columns are kept""",
            ),
        )
        CONFIG.declare(
            "input_zero_floor_jacobian_limit",
            ConfigValue(
                default=1.0,
                domain=NonNegativeFloat,
                description="Limit on trace input jacobian for adaptive floor",
                doc="""With input_zero_floor_type adaptive, jacobian column j of an input
                below its floor a_j is zeroed if max_i |J_ij| * a_j / max(|y_i|, 1/sf_i)
                exceeds this limit, i.e. changing the trace input by its floor amount
                would change an output by more than limit times its magnitude. Such
                columns come from elements at trace amounts (e.g. dpH/dMn ~ 1e14)""",
            ),
        )
        CONFIG.declare(
            "model_slack_termination",
            ConfigValue(
                default=1e-5,
                domain=NonNegativeFloat,
                description="Model slack termination tolerance",
                doc="""Trust region method terminates when model slack (sum of relative
                surrogate equation slack) is below this tolerance (with feasibility and
                step size tests). Separate from step_size_termination since trace
                outputs carry reaktoro noise at ~1e-6 relative (e.g. precipitate
                exceeding available element by 1e-12 mol), which slack has to absorb.
                Also used for disabling slack and model slack weight increase""",
            ),
        )
        _declare_funnel_options(CONFIG)
        return CONFIG


class GlobalizationStrategies:
    filter = "filter"
    funnel = "funnel"
    all = (filter, funnel)


# funnel options of pyomo.contrib.trustregion (pyomo >= 6.10.1, Hameed et al. 2026,
# https://doi.org/10.1002/aic.70258), declared here with pyomo defaults if the installed
# pyomo does not have them
_FUNNEL_OPTIONS = {
    "funnel_param_phi_min": (1e-8, "Hard floor on funnel width phi_min (> 0)"),
    "funnel_param_kappa_f": (
        0.25,
        "Funnel shrink factor kappa_f after theta-type step (0 < kappa_f < 1)",
    ),
    "funnel_param_kappa_r": (
        1.05,
        "Funnel relaxation factor kappa_r for theta-type step outside funnel (> 1)",
    ),
    "funnel_param_eta": (
        1e-4,
        "Armijo coefficient eta for f-type step sufficient decrease (0 < eta < 1)",
    ),
    "funnel_param_alpha": (
        0.5,
        "Curvature exponent alpha (declared by pyomo, not used by pyomo funnel)",
    ),
    "funnel_param_beta": (0.8, "Theta-type shrink factor beta (0 < beta < 1)"),
    "funnel_param_mu_s": (0.01, "Switching parameter mu_s (> 0)"),
}


def _declare_funnel_options(CONFIG):
    if "globalization_strategy" not in CONFIG:
        CONFIG.declare(
            "globalization_strategy",
            ConfigValue(
                default=GlobalizationStrategies.filter,
                domain=In(GlobalizationStrategies.all),
                description="Globalization strategy, filter (default) or funnel",
            ),
        )
    for key, (default, description) in _FUNNEL_OPTIONS.items():
        if key not in CONFIG:
            CONFIG.declare(
                key, ConfigValue(default=default, domain=float, description=description)
            )
    CONFIG.declare(
        "funnel_param_phi_init",
        ConfigValue(
            default=1.0,
            domain=float,
            description="Lower bound on initial funnel width",
            doc="""Initial funnel width is max(phi_min, theta_0, funnel_param_phi_init).
            pyomo uses max(phi_min, theta_0), where theta_0 is the inconsistency of the
            user's initial point. Here the surrogate is built at the starting point, so
            theta_0 is ~0 and a funnel starting at phi_min only accepts steps with
            surrogate error below phi_min (simple_desalination: 100 iterations, not
            converged). Theta is a relative error, 1.0 accepts up to ~100 % surrogate
            error at the start, funnel contracts after theta steps (6-8 iterations on
            simple_desalination, same as filter). Set to 0 for pyomo behavior.""",
        ),
    )
    CONFIG.declare(
        "funnel_armijo_radius",
        ConfigValue(
            default="initial",
            domain=In(["initial", "current"]),
            description="Radius used as scale in funnel Armijo test",
            doc="""pyomo passes the initial trust radius (config.trust_radius) to the funnel
            Armijo test (f_k - f+ >= eta * radius), current uses the current radius""",
        ),
    )
