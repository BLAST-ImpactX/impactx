"""
This file is part of ImpactX

Copyright 2025 ImpactX contributors
Authors: Parthib Roy
License: BSD-3-Clause-LBNL
"""

from impactx import elements

from ... import ctrl, state
from ...Input.defaults_helper import InputDefaultsHelper
from ...Input.lattice.ui import add_lattice_element
from ...Input.lattice.variable_handler import LatticeVariableHandler
from ...Input.visualization.lattice import update_lattice_statistics
from .python.parser import DashboardParser

# The import flushes the state part way through (@see _prepare_distribution_update). trame
# then runs the state.change listeners that are still active, this one included, and would
# import the same file again, from within the import, for as long as the state keeps changing.
_import_in_progress = False


@state.change("import_file")
def on_import_file_change(import_file, **kwargs):
    global _import_in_progress
    if not import_file or _import_in_progress:
        return

    _import_in_progress = True
    try:
        state.importing_file = True
        DashboardParser.file_details(import_file)
        populate_impactx_simulation_file_to_ui(import_file)
    except Exception as error:
        state.import_file_error = True
        state.import_file_error_message = (
            f"Unable to parse because of the following error: {error}"
        )
    finally:
        state.importing_file = False
        _import_in_progress = False


def _apply_distribution_inputs():
    """
    Push any cached distribution parameters into the UI.

    Updates all parameters in a single batch to avoid repeated
    state.dirty() calls that can disrupt trame state synchronisation.
    """
    from ...Input.utils import GeneralFunctions
    from ...Input.validation import DashboardValidation, errors_tracker

    imported_params = getattr(state, "imported_distribution_parameters", None)
    if imported_params:
        updated = False
        for param_name, raw_value in imported_params.items():
            parameter = state.selected_distribution_parameters.get(param_name)
            if parameter:
                numeric_input = GeneralFunctions.convert_to_numeric(raw_value)
                error_message = DashboardValidation.validate(
                    param_name, numeric_input, category="distribution"
                )
                parameter["value"] = numeric_input
                parameter["error_message"] = error_message
                updated = True
        if updated:
            errors_tracker.update_simulation_validation_status()
            state.dirty("selected_distribution_parameters")
        state.imported_distribution_parameters = None


def populate_impactx_simulation_file_to_ui(file) -> None:
    """
    Auto fills the dashboard with parsed inputs.

    :param file: ImpactX simulation file uploaded by the user.
    """

    imported_data = DashboardParser.parse_impactx_simulation_file(file)

    imported_distribution_data = imported_data["distribution"]
    imported_lattice_data = imported_data["lattice_elements"]
    parsed_variables = imported_data["variables"]
    non_state_inputs = ["distribution", "lattice_elements", "variables"]

    # check before changing any input, so a failed import keeps the current inputs
    unsupported_elements = sorted(
        {element["name"] for element in imported_lattice_data}
        - set(state.listOfLatticeElementParametersAndDefault)
    )
    if unsupported_elements:
        raise ValueError(
            "The dashboard does not support the lattice elements: "
            + ", ".join(unsupported_elements)
        )
    for element in imported_lattice_data:
        parameter_types = {
            name: parameter_type
            for name, _, parameter_type in state.listOfLatticeElementParametersAndDefault[
                element["name"]
            ]
        }
        left_out = InputDefaultsHelper.left_out_parameters(
            getattr(elements, element["name"]).__init__.__doc__
        )
        for name, value in element["parameters"].items():
            if name in left_out:
                raise ValueError(
                    f"The dashboard does not support the parameter '{name}' of "
                    f"{element['name']}."
                )
            # the import gives the source code, e.g., False, for a checkbox
            if parameter_types.get(name) == "bool" and value not in ("True", "False"):
                raise ValueError(
                    f"Cannot import {element['name']}({name}={value}): the "
                    f"dashboard takes only True or False."
                )

    # Update state inputs (simulation parameters, Space Charge, CSR, ISR)
    for input_name, input_value in imported_data.items():
        if hasattr(state, input_name) and input_name not in non_state_inputs:
            setattr(state, input_name, input_value)
    # the listener of the tracking mode resets the inputs it does not offer,
    # e.g., space charge of reference tracking, also if the mode is the same
    state.dirty("tracking_mode")

    _prepare_distribution_update(imported_distribution_data)
    _populate_lattice_config_to_ui(imported_lattice_data)
    _populate_lattice_config_variables_to_ui(parsed_variables)


@staticmethod
def _prepare_distribution_update(parsed_data):
    # the below two calls do not call state.change("distribution") or state.change("distribution_type")
    # since they are both part of a nested state (ie. distribution_type=["Twiss","Quadratic"]).
    parameters = parsed_data["parameters"]
    state.imported_distribution_parameters = parameters.copy() if parameters else None
    state.distribution = parsed_data["name"]
    state.distribution_type = parsed_data["type"]
    # The listener of distribution_type rebuilds the parameters and applies the
    # imported ones, also if neither the distribution nor its type change.
    state.dirty("distribution_type")
    state.flush()  # force calls state.change("distribution") and state.change("distribution_type")


@staticmethod
def _populate_lattice_config_to_ui(parsed_data):
    # Update lattice elements
    state.selected_lattice_list = []

    for lattice_element_index, element in enumerate(parsed_data):
        parsed_element = element["name"]
        parsed_parameters = element["parameters"]

        state.selected_lattice = parsed_element
        add_lattice_element()

        lattice_list_parameters = state.selected_lattice_list[lattice_element_index][
            "parameters"
        ]

        for parsed_param_name, parsed_param_value in parsed_parameters.items():
            parameter_type = None

            for parameter_info in lattice_list_parameters:
                parameter_info_name = parameter_info["parameter_name"]
                if parameter_info_name == parsed_param_name:
                    parameter_type = parameter_info["parameter_type"]
                    break

            if parameter_type == "bool":
                parsed_param_value = parsed_param_value == "True"

            if parameter_type:
                ctrl.updateLatticeElementParameters(
                    lattice_element_index,
                    parsed_param_name,
                    parsed_param_value,
                    parameter_type,
                )

    update_lattice_statistics()


@staticmethod
def _populate_lattice_config_variables_to_ui(parsed_data):
    # Remove default empty entry if it exists
    state.variables = [var for var in state.variables if var["name"]]

    for name, value in parsed_data.items():
        # Check if a variable with the same name already exists
        if not any(var["name"] == name for var in state.variables):
            state.variables.append({"name": name, "value": value, "error_message": ""})
    state.dirty("variables")
    LatticeVariableHandler.update_lattice_parameter_bindings()
    LatticeVariableHandler.update_delete_availability()
    update_lattice_statistics()
