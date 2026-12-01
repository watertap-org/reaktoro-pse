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
"""Lime softening -> acidification -> RO concentrate, three chained reaktoro blocks.

Small stand-in for watertap softening/RO flowsheets (e.g. reaktoro enabled watertap
softening_acid_ro) used to test large steps between solves, which are common in
watertap (recovery sweeps, optimization that takes large steps):
    - softening: feed + CaO dose, Calcite precipitates and is removed
    - acidification: softened water + HCl dose, inlet pH is softening outlet pH
    - RO concentrate: acidified water with (1 - recovery) of its water, inlet pH is
      acidification outlet pH, gives scaling tendency of Calcite and Gypsum
The flow of each block's inputs is set by the upstream blocks, so a change in recovery
or softening pH moves all downstream reaktoro inputs at once, and acid dose (lb 0) can be
at its bound when softening pH is close to acidification pH.

Large step scenarios (see tests/test_softening_ro.py):
    - recovery_step: square problem (softening and acid pH fixed), recovery changed
      by a large amount between solves
    - softening_ph_step: softening pH spec changed by a large amount between solves
    - optimize: minimize chemical cost - recovery credit with RO scaling tendency limit,
      started from a low recovery point
"""

from pyomo.environ import (
    ConcreteModel,
    Constraint,
    Objective,
    Var,
    assert_optimal_termination,
    value,
    units as pyunits,
)
from pyomo.util.calc_var_value import calculate_variable_from_constraint
import idaes.core.util.scaling as iscale

from reaktoro_pse.reaktoro_block import ReaktoroBlock
from reaktoro_pse.parallel_tools.reaktoro_block_manager import ReaktoroBlockManager
from reaktoro_pse.core.util_classes.cyipopt_solver import get_cyipopt_watertap_solver

__author__ = "Alexander V. Dudchenko"

# hard brackish water (mol/s, ~1 kg/s water), charge balanced
feed = {
    "H2O": 55.5,
    "Ca": 4e-3,
    "Mg": 1e-3,
    "Na": 5e-3,
    "Cl": 5e-3,
    "HCO3": 6e-3,
    "SO4": 2e-3,
}
solutes = [k for k in feed if k != "H2O"]


def main(
    hess_type="SR1",
    backend="graybox",
    parallel_mode=False,
    trust_region_options=None,
):
    m = build_model(
        hess_type=hess_type,
        backend=backend,
        parallel_mode=parallel_mode,
        trust_region_options=trust_region_options,
    )
    initialize(m)
    solve(m)
    recovery_step(m, 0.85)
    display_results(m)
    return m


def build_model(
    hess_type="SR1",
    backend="graybox",
    parallel_mode=False,
    trust_region_options=None,
    recycle=False,
):
    """recycle: part of RO concentrate is recycled to softening inlet (brine recycle as
    in high recovery softening/RO pilots), so recovery changes all reaktoro inputs"""
    m = ConcreteModel()
    m.recycle = recycle
    m.feed_composition = Var(
        list(feed.keys()), initialize=feed, units=pyunits.mol / pyunits.s
    )
    m.feed_composition.fix()
    m.temperature = Var(initialize=293.15, units=pyunits.K)
    m.temperature.fix()
    m.pressure = Var(initialize=101325, units=pyunits.Pa)
    m.pressure.fix()
    m.feed_pH = Var(initialize=7.5, units=pyunits.dimensionless)
    m.feed_pH.fix()

    m.lime_dose = Var(initialize=2e-3, bounds=(0, 0.02), units=pyunits.mol / pyunits.s)
    m.acid_dose = Var(initialize=1e-4, bounds=(0, 0.02), units=pyunits.mol / pyunits.s)
    m.water_recovery = Var(initialize=0.5, bounds=(0.1, 0.95))
    # fraction of concentrate recycled to softening inlet
    m.recycle_fraction = Var(initialize=0.5 if recycle else 0, bounds=(0, 0.95))
    m.recycle_fraction.fix()
    m.softening_inlet = Var(
        list(feed.keys()), initialize=feed, units=pyunits.mol / pyunits.s
    )

    if parallel_mode:
        m.reaktoro_manager = ReaktoroBlockManager(backend=backend)
    else:
        m.reaktoro_manager = None
    hess_options = {} if hess_type is None else {"hessian_type": hess_type}
    common = dict(
        reaktoro_block_manager=m.reaktoro_manager,
        backend=backend,
        hessian_options=hess_options,
    )
    if trust_region_options is not None and not parallel_mode:
        common["trust_region_options"] = trust_region_options

    """ softening, calcite precipitates """
    m.softening_outputs = Var(
        [("pH", None), ("speciesAmount", "Calcite")], initialize=1e-4
    )
    m.softening_outputs[("pH", None)].set_value(9)
    m.softening_block = ReaktoroBlock(
        aqueous_phase={
            "composition": m.softening_inlet,
            "convert_to_rkt_species": True,
            "activity_model": "ActivityModelPitzer",
        },
        mineral_phase={"phase_components": ["Calcite"]},
        system_state={
            "temperature": m.temperature,
            "pressure": m.pressure,
            "pH": m.feed_pH,
        },
        chemistry_modifier={"CaO": m.lime_dose},
        outputs=m.softening_outputs,
        build_speciation_block=True,
        **common,
    )

    """ softened water, calcite removed """
    m.softened_composition = Var(
        list(feed.keys()), initialize=feed, units=pyunits.mol / pyunits.s
    )
    calcite = (
        m.softening_outputs[("speciesAmount", "Calcite")] * pyunits.mol / pyunits.s
    )
    added = {"Ca": m.lime_dose}
    removed = {"Ca": calcite, "HCO3": calcite}

    @m.Constraint(list(feed.keys()))
    def eq_softened_composition(b, ion):
        return m.softened_composition[ion] == (
            m.softening_inlet[ion] + added.get(ion, 0) - removed.get(ion, 0)
        )

    """ acidification, inlet pH from softening """
    m.acid_outputs = Var([("pH", None)], initialize=8)
    m.acid_block = ReaktoroBlock(
        aqueous_phase={
            "composition": m.softened_composition,
            "convert_to_rkt_species": True,
            "activity_model": "ActivityModelPitzer",
        },
        system_state={
            "temperature": m.temperature,
            "pressure": m.pressure,
            "pH": m.softening_outputs[("pH", None)],
        },
        chemistry_modifier={"HCl": m.acid_dose},
        outputs=m.acid_outputs,
        build_speciation_block=True,
        **common,
    )

    """ RO concentrate, all solutes retained, inlet pH from acidification """
    m.concentrate_composition = Var(
        list(feed.keys()), initialize=feed, units=pyunits.mol / pyunits.s
    )
    m.acid_HCl = {"Cl": m.acid_dose}

    @m.Constraint(list(feed.keys()))
    def eq_concentrate_composition(b, ion):
        if ion == "H2O":
            return m.concentrate_composition[ion] == m.softened_composition[ion] * (
                1 - m.water_recovery
            )
        return m.concentrate_composition[ion] == (
            m.softened_composition[ion] + m.acid_HCl.get(ion, 0)
        )

    # softening inlet: feed + recycled concentrate (inlet pH is taken as feed pH)
    @m.Constraint(list(feed.keys()))
    def eq_softening_inlet(b, ion):
        return m.softening_inlet[ion] == (
            m.feed_composition[ion]
            + m.recycle_fraction * m.concentrate_composition[ion]
        )

    m.ro_outputs = Var(
        [("scalingTendency", "Calcite"), ("scalingTendency", "Gypsum")],
        initialize=1,
    )
    m.ro_block = ReaktoroBlock(
        aqueous_phase={
            "composition": m.concentrate_composition,
            "convert_to_rkt_species": True,
            "activity_model": "ActivityModelPitzer",
        },
        system_state={
            "temperature": m.temperature,
            "pressure": m.pressure,
            "pH": m.acid_outputs[("pH", None)],
        },
        outputs=m.ro_outputs,
        build_speciation_block=True,
        **common,
    )
    if parallel_mode:
        m.reaktoro_manager.build_reaktoro_blocks()
    scale_model(m)
    return m


def scale_model(m):
    for key in feed:
        sf = 1 / feed[key]
        for var in (
            m.feed_composition,
            m.softened_composition,
            m.concentrate_composition,
            m.softening_inlet,
        ):
            iscale.set_scaling_factor(var[key], sf)
        iscale.constraint_scaling_transform(m.eq_softened_composition[key], sf)
        iscale.constraint_scaling_transform(m.eq_concentrate_composition[key], sf)
        iscale.constraint_scaling_transform(m.eq_softening_inlet[key], sf)
    iscale.set_scaling_factor(m.lime_dose, 1e3)
    iscale.set_scaling_factor(m.acid_dose, 1e3)
    iscale.set_scaling_factor(m.water_recovery, 1)


def initialize(m, recovery=0.5, lime_dose=2e-3, acid_dose=1e-4):
    """initialize blocks in flowsheet order at fixed doses and recovery"""
    m.lime_dose.fix(lime_dose)
    m.acid_dose.fix(acid_dose)
    m.water_recovery.fix(recovery)
    # recycle loop guess, steady state of loop without softening (all solutes retained)
    f = value(m.recycle_fraction)
    for ion in feed:
        if ion == "H2O":
            conc = feed[ion] * (1 - recovery) / (1 - f * (1 - recovery))
        else:
            conc = feed[ion] / (1 - f)
        m.concentrate_composition[ion].set_value(conc)
        calculate_variable_from_constraint(
            m.softening_inlet[ion], m.eq_softening_inlet[ion]
        )
    m.softening_block.initialize()
    for ion in m.eq_softened_composition:
        calculate_variable_from_constraint(
            m.softened_composition[ion], m.eq_softened_composition[ion]
        )
    m.acid_block.initialize()
    for ion in m.eq_concentrate_composition:
        calculate_variable_from_constraint(
            m.concentrate_composition[ion], m.eq_concentrate_composition[ion]
        )
    m.ro_block.initialize()


def set_specs(m, softening_pH=9.5, acid_pH=8.0, recovery=None, ro_calcite_scaling=None):
    """square problem: lime dose from softening pH spec, acid dose from acidification
    pH spec, or (ro_calcite_scaling given, acid_pH None) from RO calcite scaling
    tendency spec, so recovery changes move acid dose and acidification pH"""
    m.lime_dose.unfix()
    m.acid_dose.unfix()
    m.softening_outputs[("pH", None)].fix(softening_pH)
    if ro_calcite_scaling is not None:
        m.acid_outputs[("pH", None)].unfix()
        m.ro_outputs[("scalingTendency", "Calcite")].fix(ro_calcite_scaling)
    else:
        m.acid_outputs[("pH", None)].fix(acid_pH)
        m.ro_outputs[("scalingTendency", "Calcite")].unfix()
    if recovery is not None:
        m.water_recovery.fix(recovery)


def solve(
    m, softening_pH=9.5, acid_pH=8.0, recovery=None, ro_calcite_scaling=None, tee=True
):
    set_specs(
        m,
        softening_pH=softening_pH,
        acid_pH=acid_pH,
        recovery=recovery,
        ro_calcite_scaling=ro_calcite_scaling,
    )
    return _solve(m, tee)


def recovery_step(m, recovery, tee=True):
    """large step in recovery between solves (doses follow from pH specs)"""
    m.water_recovery.fix(recovery)
    return _solve(m, tee)


def softening_ph_step(m, softening_pH, tee=True):
    """large step in softening pH spec between solves"""
    m.softening_outputs[("pH", None)].fix(softening_pH)
    return _solve(m, tee)


def setup_optimization(m, max_calcite_scaling=1.0, recovery_value=1.0):
    """minimize chemical cost - recovery credit, RO calcite scaling tendency limited,
    softening and acidification pH free (bounded)"""
    m.lime_dose.unfix()
    m.acid_dose.unfix()
    m.water_recovery.unfix()
    m.softening_outputs[("pH", None)].unfix()
    m.softening_outputs[("pH", None)].setlb(7)
    m.softening_outputs[("pH", None)].setub(11)
    m.acid_outputs[("pH", None)].unfix()
    m.acid_outputs[("pH", None)].setlb(5)
    m.acid_outputs[("pH", None)].setub(9)
    m.ro_outputs[("scalingTendency", "Calcite")].setub(max_calcite_scaling)
    m.ro_outputs[("scalingTendency", "Gypsum")].setub(max_calcite_scaling)
    m.objective = Objective(
        expr=(m.lime_dose + m.acid_dose) * 100 - recovery_value * m.water_recovery
    )


def optimize(m, tee=True):
    return _solve(m, tee)


def _solve(m, tee=True):
    result = get_cyipopt_watertap_solver().solve(m, tee=tee)
    assert_optimal_termination(result)
    return result


def get_results(m):
    return {
        "recovery": value(m.water_recovery),
        "lime dose (mol/s)": value(m.lime_dose),
        "acid dose (mol/s)": value(m.acid_dose),
        "softening pH": value(m.softening_outputs[("pH", None)]),
        "acid pH": value(m.acid_outputs[("pH", None)]),
        "calcite removed (mol/s)": value(
            m.softening_outputs[("speciesAmount", "Calcite")]
        ),
        "RO calcite scaling tendency": value(
            m.ro_outputs[("scalingTendency", "Calcite")]
        ),
        "RO gypsum scaling tendency": value(
            m.ro_outputs[("scalingTendency", "Gypsum")]
        ),
    }


def display_results(m):
    for key, val in get_results(m).items():
        print(f"{key}: {val:.5g}")


if __name__ == "__main__":
    main()
