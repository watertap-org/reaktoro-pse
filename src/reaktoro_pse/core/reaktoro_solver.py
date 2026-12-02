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
import reaktoro as rkt

import numpy as np
from reaktoro_pse.core.util_classes.rkt_inputs import RktInputTypes
from reaktoro_pse.core.reaktoro_state import ReaktoroState
from reaktoro_pse.core.reaktoro_outputs import (
    ReaktoroOutputSpec,
)
from reaktoro_pse.core.reaktoro_inputs import (
    ReaktoroInputSpec,
)
from reaktoro_pse.core.reaktoro_jacobian import (
    ReaktoroJacobianSpec,
)
from reaktoro_pse.core.util_classes.hessian_functions import (
    HESSIAN_DEFAULTS,
    accepts_deprecated_hessian_options,
)
import cyipopt
import idaes.logger as idaeslog

__author__ = "Alexander V. Dudchenko, Ben Knueven, Ilayda Akkor"

_log = idaeslog.getLogger(__name__)
# class to setup reaktor solver for reaktoro


class ReaktoroSolverExport:
    def __init__(self):
        self.epsilon = None
        self.tolerance = None
        self.presolve = None
        self.presolve_tolerance = None
        self.presolve_epsilon = None
        self.max_iters = None
        self.presolve_max_iters = None
        self.hessian_type = None
        self.block_name = None


class ReaktoroSolver:
    def __init__(
        self,
        reaktoro_state,
        reaktoro_input_specs,
        reaktoro_output_specs,
        reaktoro_jacobian_specs,
        block_name=None,
        maximum_failed_solves=2,
    ):
        self.block_name = block_name
        self.state = reaktoro_state
        if isinstance(self.state, ReaktoroState) == False:
            raise TypeError("Reator jacobian require rektoroState class")
        self.input_specs = reaktoro_input_specs
        if isinstance(self.input_specs, ReaktoroInputSpec) == False:
            raise TypeError("Reator outputs require ReaktoroOutputSpec class")
        self.output_specs = reaktoro_output_specs
        if isinstance(self.output_specs, ReaktoroOutputSpec) == False:
            raise TypeError("Reator outputs require ReaktoroOutputSpec class")
        self.jacobian_specs = reaktoro_jacobian_specs
        if isinstance(self.jacobian_specs, ReaktoroJacobianSpec) == False:
            raise TypeError("Reator outputs require ReaktoroOutputSpec class")
        self.solver_options = rkt.EquilibriumOptions()
        self.presolve_options = rkt.EquilibriumOptions()

        existing_constraints = self.input_specs.equilibrium_specs.namesConstraints()

        existing_variables = self.input_specs.equilibrium_specs.namesControlVariables()
        _log.info(f"rktSolver inputs: {existing_variables}")
        _log.info(f"rktSolver constraints: {existing_constraints}")
        self.solver = rkt.EquilibriumSolver(self.input_specs.equilibrium_specs)
        self.conditions = rkt.EquilibriumConditions(self.input_specs.equilibrium_specs)

        self.sensitivity = rkt.EquilibriumSensitivity(
            self.input_specs.equilibrium_specs
        )
        self.set_solver_options()
        self.set_system_bounds()
        self._sequential_fails = 0
        self._max_fails = maximum_failed_solves
        self._input_params = {}
        self._old_input_params = {}
        self.jacobian_scaling_values = None

    def export_config(self):
        export_object = ReaktoroSolverExport()
        export_object.epsilon = self.solver_options.epsilon
        export_object.tolerance = self.solver_options.optima.convergence.tolerance
        export_object.presolve = self.presolve
        export_object.presolve_tolerance = (
            self.presolve_options.optima.convergence.tolerance
        )
        export_object.presolve_epsilon = self.presolve_options.epsilon
        export_object.max_iters = self.solver_options.optima.maxiters
        export_object.presolve_max_iters = self.presolve_options.optima.maxiters
        export_object.hessian_type = self.hessian_type
        export_object.quasi_newton_initialization_type = (
            self.quasi_newton_initialization_type
        )
        export_object.quasi_newton_init_min_value = self.quasi_newton_init_min_value
        export_object.quasi_newton_init_max_value = self.quasi_newton_init_max_value
        export_object.quasi_newton_init_const_value = self.quasi_newton_init_const_value
        export_object.lbfgs_memory = self.lbfgs_memory
        export_object.quasi_newton_epsilon = self.quasi_newton_epsilon
        export_object.sr1_skip_tolerance = self.sr1_skip_tolerance
        export_object.quasi_newton_update_cap = self.quasi_newton_update_cap
        export_object.quasi_newton_norm_cap = self.quasi_newton_norm_cap
        export_object.hessian_input_scaling = self.hessian_input_scaling
        export_object.block_name = self.block_name
        export_object.auto_scale_constraint = self.auto_scale_constraint
        return export_object

    def load_from_export_object(self, export_object):
        self.block_name = export_object.block_name
        self.set_solver_options(
            export_object.epsilon,
            export_object.tolerance,
            export_object.presolve,
            export_object.presolve_tolerance,
            export_object.presolve_epsilon,
            export_object.max_iters,
            export_object.presolve_max_iters,
            export_object.hessian_type,
            export_object.quasi_newton_initialization_type,
            export_object.quasi_newton_init_min_value,
            export_object.quasi_newton_init_max_value,
            export_object.quasi_newton_init_const_value,
            export_object.lbfgs_memory,
            export_object.quasi_newton_epsilon,
            export_object.auto_scale_constraint,
            sr1_skip_tolerance=getattr(
                export_object,
                "sr1_skip_tolerance",
                HESSIAN_DEFAULTS["sr1_skip_tolerance"],
            ),
            quasi_newton_update_cap=getattr(
                export_object,
                "quasi_newton_update_cap",
                HESSIAN_DEFAULTS["quasi_newton_update_cap"],
            ),
            quasi_newton_norm_cap=getattr(
                export_object,
                "quasi_newton_norm_cap",
                HESSIAN_DEFAULTS["quasi_newton_norm_cap"],
            ),
            hessian_input_scaling=getattr(
                export_object,
                "hessian_input_scaling",
                HESSIAN_DEFAULTS["hessian_input_scaling"],
            ),
        )

    def equilibrate_state(self):
        self.state.equilibrate_state()

    def display_state(self):
        print(self.state.state)

    @accepts_deprecated_hessian_options
    def set_solver_options(
        self,
        epsilon=1e-32,
        tolerance=1e-8,
        presolve=False,
        presolve_tolerance=1e-8,
        presolve_epsilon=1e-12,
        max_iters=500,
        presolve_max_iters=500,
        hessian_type=HESSIAN_DEFAULTS["hessian_type"],
        quasi_newton_initialization_type=HESSIAN_DEFAULTS[
            "quasi_newton_initialization_type"
        ],
        quasi_newton_init_min_value=HESSIAN_DEFAULTS["quasi_newton_init_min_value"],
        quasi_newton_init_max_value=HESSIAN_DEFAULTS["quasi_newton_init_max_value"],
        quasi_newton_init_const_value=HESSIAN_DEFAULTS["quasi_newton_init_const_value"],
        lbfgs_memory=HESSIAN_DEFAULTS["lbfgs_memory"],
        quasi_newton_epsilon=HESSIAN_DEFAULTS["quasi_newton_epsilon"],
        auto_scale_constraint=True,
        sr1_skip_tolerance=HESSIAN_DEFAULTS["sr1_skip_tolerance"],
        quasi_newton_update_cap=HESSIAN_DEFAULTS["quasi_newton_update_cap"],
        quasi_newton_norm_cap=HESSIAN_DEFAULTS["quasi_newton_norm_cap"],
        hessian_input_scaling=HESSIAN_DEFAULTS["hessian_input_scaling"],
    ):
        """configuration for reaktro solver

        Keyword arguments:
        tolerance -- reaktoro solver tolerance (default: 1e-32)
        max_iters -- maxium iterations for reaktoro solver (default: 200)
        presolve -- presolve the model useing "presolve_tolerance" first (default: False)
        presolve_tolerance -- presolve tolerance if enabled (default: 1e-12)
        presolve_max_iters -- maximum iterations for presolve call if enabled (default: 200)
        """
        self.solver_options.epsilon = epsilon
        self.solver_options.optima.maxiters = max_iters
        self.solver_options.optima.convergence.tolerance = tolerance
        self.presolve_options.epsilon = presolve_epsilon
        self.presolve_options.optima.maxiters = presolve_max_iters
        self.presolve_options.optima.convergence.tolerance = presolve_tolerance
        self.presolve = presolve
        self.solver.setOptions(self.solver_options)
        self.hessian_type = hessian_type
        self.quasi_newton_initialization_type = quasi_newton_initialization_type
        self.quasi_newton_init_min_value = quasi_newton_init_min_value
        self.quasi_newton_init_max_value = quasi_newton_init_max_value
        self.quasi_newton_init_const_value = quasi_newton_init_const_value
        self.lbfgs_memory = lbfgs_memory
        self.quasi_newton_epsilon = quasi_newton_epsilon
        self.sr1_skip_tolerance = sr1_skip_tolerance
        self.quasi_newton_update_cap = quasi_newton_update_cap
        self.quasi_newton_norm_cap = quasi_newton_norm_cap
        self.hessian_input_scaling = hessian_input_scaling
        self.auto_scale_constraint = auto_scale_constraint

    def set_system_bounds(
        self,
        temperature_bounds=(10, 10000),
        pressure_bounds=(1, 10000),
    ):
        self.conditions.setLowerBoundPressure(pressure_bounds[0])
        self.conditions.setUpperBoundPressure(pressure_bounds[1])
        self.conditions.setLowerBoundTemperature(temperature_bounds[0])
        self.conditions.setUpperBoundTemperature(temperature_bounds[1])

    def set_custom_bound(self, custom_bound, value, index=None):
        # setting custom bounds, eg titrants etc.
        if index == None:
            getattr(self.conditions, custom_bound)(value)
        else:
            getattr(self.conditions, custom_bound)(index, value)

    def update_specs(self, params, use_temp):
        for input_key in self.input_specs.rkt_inputs.rkt_input_list:
            input_obj = self.input_specs.rkt_inputs[input_key]
            if params is None and use_temp is False:
                value = input_obj.get_value(
                    update_temp=True,
                    apply_conversion=True,
                )
            elif use_temp:
                value = input_obj.get_temp_value()
            else:
                value = params.get(input_key)
                input_obj.set_temp_value(value)
            input_obj.set_rkt_scaling_factor(value, compute_scale_factor=True)
            unit = input_obj.main_unit
            self._input_params[input_key] = value
            if input_key == RktInputTypes.temperature:
                self.conditions.temperature(value, unit)
            elif input_key == RktInputTypes.pressure:
                self.conditions.pressure(value, unit)
            elif input_key == RktInputTypes.enthalpy:
                self.conditions.enthalpy(value, unit)
            else:
                # TODO figure out how deal with units...
                self.conditions.set(input_obj.get_rkt_input_name(), value)
        if self.auto_scale_constraint:
            self.update_scaling_factors()

    def update_scaling_factors(self):
        for constraint in self.input_specs.rkt_constraints:
            # grab the constraint object
            constraint_obj = self.input_specs.rkt_constraints[constraint]
            # Constraints are always summing across inputs
            # either total sum of speices converted to amount of elements
            # H=2*H2O+3*HCO3 etc.
            # sum of species used for charge neutrality constraint
            # charge= sum(charge_species_i*mol_species_i for i in all true species)
            # the total scaling factor is then inverse sum of
            # input values being summed or a single value if no summation occurs
            sf = 0
            for rkt_input, rkt_multiplier in constraint_obj:
                sf += (rkt_input.rkt_scaling_factor / rkt_multiplier) ** -1
            # print(constraint, sf)
            constraint_obj.scaling_factor = sf**-1

    def get_outputs(self):
        output_arr = []
        for key, obj in self.output_specs.rkt_outputs.items():
            val = self.output_specs.evaluate_property(obj, update_values_in_object=True)
            output_arr.append(val)
        return output_arr

    def get_jacobian(self):
        self.tempJacobianMatrix = self.sensitivity.dudw()
        self.jacobian_specs.update_jacobian_absolute_values()
        jac_matrix = []
        for input_key in self.input_specs.rkt_inputs.rkt_input_list:
            input_obj = self.input_specs.rkt_inputs[input_key]
            jac_row = self.jacobian_specs.get_jacobian(
                self.tempJacobianMatrix, input_obj
            )
            jac_matrix.append(jac_row)

        return np.array(jac_matrix).T  # needs to transpose

    def solve_reaktoro_block(
        self,
        params=None,
        use_temp=False,
        display=False,
        presolve=False,
    ):
        # here we solve reaktor model and return the jacobian matrix and solution, as
        # Cell as update relevant reaktoroSpecs
        self.update_specs(params, use_temp)
        solve_failed = False
        try:

            result = self.try_solve(presolve)
            self.outputs = self.get_outputs()
            self.jacobian_matrix = self.get_jacobian()

        except RuntimeError:
            solve_failed = True
        if solve_failed or result.succeeded() == False or display:
            _log.warning(
                f"warning, solve was not successful for {self.block_name}, fail# {self._sequential_fails}"
            )
            _log.warning("----inputs were -----")
            for key, value in self._input_params.items():
                _log.warning(
                    f"{key}: {value}, prior input was: {self._old_input_params.get(key,None)}, delta: {value - self._old_input_params.get(key,0)}"
                )
            self._sequential_fails += 1
            if self._sequential_fails > self._max_fails:
                raise RuntimeError(
                    "Number of failed solves exceed maximum allowed number"
                )
            raise cyipopt.CyIpoptEvaluationError
        else:
            self._sequential_fails = 0
        return self.jacobian_matrix, self.outputs

    def try_solve(self, presolve=False):
        if self.presolve or presolve:
            # solve to loose tolerance first if selected
            self.solver.setOptions(self.presolve_options)
            r = self.solver.solve(
                self.state.state,
                self.sensitivity,
                self.conditions,
            )
            if r.succeeded() == False:
                _log.info(f"presolve {r.succeeded()}")
        self.solver.setOptions(self.solver_options)
        result = self.solver.solve(
            self.state.state,
            self.sensitivity,
            self.conditions,
        )
        self.output_specs.update_supported_props()
        if result.succeeded():
            for input_key, value in self._input_params.items():
                self._old_input_params[input_key] = value
        return result

    def get_jacobian_scaling(self):
        raise NotImplementedError("This method gets updated by ReaktoroBlockBuilder")

    def get_input_scaling(self):
        raise NotImplementedError("This method gets updated by ReaktoroBlockBuilder")
