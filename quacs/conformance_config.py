"""A QUACS configuration that checks whether CheMPAS runs QUACS parameterizations correctly.

Set `config_quacs_config_file` to the path of this file and `config_quacs_check_conformance`
to true in the `&quacs` namelist record. MPAS then writes the results of the checks to its
log at the end of a run.
"""

from quacs import PerCell
from quacs.conformance import ExtraDimensionCheck, VerticalOrderCheck, default_checks

checks = default_checks()

class base_state_pressure(PerCell[float]):
    """base-state pressure"""

    units = "Pa"

vertical_order = VerticalOrderCheck(base_state_pressure, increases_upward=False)
extra_dims = ExtraDimensionCheck(size=3)

hooks = {
    "initial_conditions": [*checks],
    "before_dynamics": [*checks, vertical_order, extra_dims],
}

mapping = {
    base_state_pressure: "pressure_base",
}
