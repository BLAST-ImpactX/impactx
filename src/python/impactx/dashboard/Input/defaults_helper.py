"""
This file is part of ImpactX

Copyright 2025 ImpactX contributors
Authors: Parthib Roy
License: BSD-3-Clause-LBNL
"""

import inspect
import re
from typing import Callable, Dict, List, Type

from impactx.distribution_input_helpers import twiss

# parameter types that the dashboard can edit; "list" is a list of numbers
EDITABLE_TYPES = {"int", "float", "str", "bool", "list"}


class InputDefaultsHelper:
    """
    Methods in this class are used to dynamically parse
    core ImpactX data (default values, docstrings, etc.)
    """

    @staticmethod
    def get_docstrings(
        class_names: List[Type], default_list: Dict[str, any]
    ) -> Dict[str, str]:
        """
        Retrieves docstrings for each method and property
        in the provided clases.

        :param classes: The class names to parse docstrings with.
        :param defaults_list: The dictionary of defaults value.
        """

        docstrings = {}

        for each_class in class_names:
            for name, attribute in inspect.getmembers(each_class):
                if name not in default_list:
                    continue

                is_method = inspect.isfunction(attribute)
                is_property = inspect.isdatadescriptor(attribute)

                if is_method or is_property:
                    docstring = inspect.getdoc(attribute) or ""
                    docstrings[name] = docstring

        distribution_tooltips = InputDefaultsHelper.get_tooltips_from_param(twiss)
        docstrings.update(distribution_tooltips)

        return docstrings

    @staticmethod
    def get_tooltips_from_param(function: Callable) -> Dict[str, str]:
        """
        Extract all ':param name: description' entries from a function's docstring.

        Example:
            :param beta_x: Beta function value in the x dimension.
            :param emitt_x: Emittance function value in the x dimension.

        This will produce:
            {
                "beta_x": "Beta function value in the x dimension.",
                "emitt_x": "Emittance function value in the x dimension."
            }

        :param function: The function whose docstring you want to parse.
        :return: A dict mapping each parameter name to its description.
        """
        tooltip_results = {}
        docstring = inspect.getdoc(function) or ""
        pattern = re.compile(r"^\s*:param\s+(\w+)\s*:\s*(.+)$", re.MULTILINE)
        pattern_matches = list(pattern.finditer(docstring))

        if not pattern_matches:
            raise ValueError(
                f"Found no docstrings to parse in function {function.__name__}"
            )

        for match in pattern_matches:
            param_name = match.group(1)
            param_description = match.group(2)
            tooltip_results[param_name] = param_description

        return tooltip_results

    # -----------------------------------------------------------------------------
    # Class, parameter, default value, and default type retrievals
    # -----------------------------------------------------------------------------

    @staticmethod
    def find_classes(module_name):
        """
        Returns a list of all classes in the given module.
        :param module_name: The module to inspect.
        :return: A list of tuples containing class names.
        """

        # Container / utility classes that are not user-selectable elements.
        _SKIP_CLASSES = {"KnownElementsList", "FilteredElementsList"}

        results = []
        for name in dir(module_name):
            if name in _SKIP_CLASSES:
                continue
            attr = getattr(module_name, name)
            if inspect.isclass(attr):
                results.append((name, attr))
        return results

    @staticmethod
    def find_init_docstring_for_classes(classes):
        """
        Retrieves the __init__ docstring of the given classes.
        :param classes: A list of typles containing class names.
        :return: A dictionary with class names as keys and their __init__ docstrings as values.
        """

        if not isinstance(classes, (list, tuple)):
            raise TypeError("The 'classes' argument must be a list or tuple.")

        docstrings = {}
        for name, cls in classes:
            init_method = getattr(cls, "__init__", None)
            if init_method:
                docstring = cls.__init__.__doc__
                if docstring is not None:
                    docstrings[name] = docstring
        return docstrings

    @staticmethod
    def positional_parameters(cls) -> List[str]:
        """
        Returns the names of the parameters that can be passed by position, in
        order: those before the keyword-only marker * in the signature.

        :param cls: The class, e.g., elements.BeamMonitor.
        :return: A list of parameter names.
        """
        docstring = getattr(cls.__init__, "__doc__", None) or ""
        signature = re.search(r"\((.*?)\)", docstring)
        if signature is None:
            return []

        names = []
        for parameter in signature.group(1).split(","):
            parameter = parameter.strip()
            if parameter == "*":
                break
            if parameter.startswith("self"):
                continue
            names.append(parameter.split(":", 1)[0].split("=", 1)[0].strip())
        return names

    @staticmethod
    def extract_parameters(docstring):
        """
        Parses specific information from docstrings.
        Aimed to retrieve parameter names, values, and types.
        :param docstring: The docstring to parse.
        :return: A list of tuples containing parameter names, default values, and types.
        """

        parameters = []
        docstring = re.search(r"\((.*?)\)", docstring).group(
            1
        )  # Return class name and init signature
        # not at the commas in brackets, e.g., of typing.Annotated[ArrayLike, float64]
        docstring = re.split(r",(?![^\[]*\])", docstring)

        for parameter in docstring:
            if parameter.startswith("self"):
                continue
            # the keyword-only marker is not a parameter
            if parameter.strip() == "*":
                continue

            name = parameter
            default = None
            parameter_type = "Any"

            if ":" in parameter:
                split_by_semicolon = parameter.split(":", 1)
                name = split_by_semicolon[0].strip()
                type_and_default = split_by_semicolon[1].strip()
                if "=" in type_and_default:
                    split_by_equals = type_and_default.split("=", 1)
                    parameter_type = split_by_equals[0].strip()
                    default = split_by_equals[1].strip()
                    if default.startswith("'") and default.endswith("'"):
                        default = default[1:-1]
                else:
                    parameter_type = type_and_default

            for optional_prefix in ("typing.Optional[", "Optional["):
                if parameter_type.startswith(
                    optional_prefix
                ) and parameter_type.endswith("]"):
                    parameter_type = parameter_type[len(optional_prefix) : -1]
                    break

            if parameter_type.startswith(("typing.SupportsFloat", "SupportsFloat")):
                parameter_type = "float"
            elif parameter_type.startswith(("typing.SupportsInt", "SupportsInt")):
                parameter_type = "int"
            elif parameter_type == "str | None":
                parameter_type = "str"
            elif parameter_type.startswith(
                ("collections.abc.Sequence[typing.SupportsFloat", "Sequence[float")
            ):
                parameter_type = "list"

            parameters.append((name, default, parameter_type))

        return parameters

    @staticmethod
    def left_out_parameters(docstring) -> List[str]:
        """
        Returns the names of the optional parameters that the dashboard cannot edit,
        e.g., arrays. It leaves them out.

        :param docstring: The __init__ docstring of the class.
        :return: A list of parameter names.
        """
        return [
            name
            for name, default, parameter_type in InputDefaultsHelper.extract_parameters(
                docstring
            )
            if default == "None" and parameter_type not in EDITABLE_TYPES
        ]

    @staticmethod
    def class_parameters_with_defaults(module_name):
        """
        Given a module name, outputs a dictionary of class names and their parameters.
        Keys are class names, and values are lists of parameter information (name, default value, type).
        Optional parameters that the dashboard cannot edit, e.g., arrays, are left out.
        Classes with a required parameter that the dashboard cannot edit, e.g., a matrix, are left out.
        :param module_name: The module to inspect.
        :return: A dictionary with class names as keys and parameter information as values.
        """

        classes = InputDefaultsHelper.find_classes(module_name)
        docstrings = InputDefaultsHelper.find_init_docstring_for_classes(classes)

        result = {}

        for class_name, docstring in docstrings.items():
            left_out = InputDefaultsHelper.left_out_parameters(docstring)
            parameters = [
                parameter
                for parameter in InputDefaultsHelper.extract_parameters(docstring)
                if parameter[0] not in left_out
            ]
            if all(
                parameter_type in EDITABLE_TYPES for _, _, parameter_type in parameters
            ):
                result[class_name] = parameters

        return result

    @staticmethod
    def select_classes(module_name):
        """
        Given a module name, outputs a list of all class names in the module.
        :param module_name: The module to inspect.
        :return: A list of class names.
        """

        return list(InputDefaultsHelper.class_parameters_with_defaults(module_name))
