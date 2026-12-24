/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#include "initialization/Algorithms.H"

#include <ablastr/warn_manager/WarnManager.H>

#include <AMReX.H>
#include <AMReX_ParmParse.H>

#include <algorithm>  // for std::transform
#include <stdexcept>
#include <string>


namespace impactx
{
namespace
{
    /** Warn about a deprecated value of an input option
     *
     * Recording a warning needs AMReX, but options can be read from Python before AMReX is
     * initialized. No warning is recorded then: tracking reads the options again.
     *
     * @param option name of the input option
     * @param value deprecated value that was set
     * @param replacement value to use instead
     * @param priority priority of the warning
     */
    void
    warn_deprecated_value (
        std::string const & option,
        std::string const & value,
        std::string const & replacement,
        ablastr::warn_manager::WarnPriority priority
    )
    {
        if (!amrex::Initialized()) { return; }

        ablastr::warn_manager::WMRecordWarning(
            option,
            "The option " + option + " = " + value + " is deprecated and will be removed in a future version of ImpactX. "
            "Please use " + option + " = " + replacement + " instead.",
            priority
        );
    }
} // namespace

    SpaceChargeAlgo
    get_space_charge_algo ()
    {
        amrex::ParmParse const pp_algo("algo");
        std::string space_charge;
        bool has_space_charge = pp_algo.query("space_charge", space_charge);

        if (!has_space_charge) { return SpaceChargeAlgo::False; }

        // TODO: at some point, remove backwards compatibility to pre 25.03
        std::string space_charge_lower = space_charge;
        std::transform(space_charge.begin(), space_charge.end(), space_charge_lower.begin(),
               [](unsigned char c){ return std::tolower(c); });
        if (space_charge == "1" || space_charge_lower == "true" || space_charge_lower == "on")
        {
            warn_deprecated_value("algo.space_charge", space_charge, "3D", ablastr::warn_manager::WarnPriority::high);
            return SpaceChargeAlgo::True_3D;
        }
        if (space_charge == "0")
        {
            warn_deprecated_value("algo.space_charge", space_charge, "false", ablastr::warn_manager::WarnPriority::high);
            return SpaceChargeAlgo::False;
        }

        if (space_charge_lower == "false" || space_charge_lower == "off")
        {
            return SpaceChargeAlgo::False;
        }
        else if (space_charge == "3D")
        {
            return SpaceChargeAlgo::True_3D;
        }
        else if (space_charge == "Gauss3D")
        {
            return SpaceChargeAlgo::Gauss3D;
        }
        else if (space_charge == "Gauss2p5D")
        {
            return SpaceChargeAlgo::Gauss2p5D;
        }
        else if (space_charge == "2D")
        {
            return SpaceChargeAlgo::True_2D;
        }
        else if (space_charge == "2p5D")
        {
            return SpaceChargeAlgo::True_2p5D;
        }
        else
        {
            throw std::runtime_error("algo.space_charge = " + space_charge + " is not a valid option");
        }
    }

    std::string
    to_string (SpaceChargeAlgo sca)
    {
        std::string const str = amrex::getEnumNameString(sca);

        // strip True_ prefix, which we only added because var names / enum member names
        // cannot start with a number
        std::string const true_prefix = "True_";
        if (str.find(true_prefix) == 0)
        {
            return str.substr(true_prefix.length());
        }

        return str;
    }

    CSR_Algo
    get_csr_algo ()
    {
        amrex::ParmParse const pp_algo("algo");
        std::string csr;
        bool has_csr = pp_algo.query("csr", csr);

        if (!has_csr) { return CSR_Algo::False; }

        // TODO: at some point, remove backwards compatibility
        std::string csr_lower = csr;
        std::transform(csr.begin(), csr.end(), csr_lower.begin(),
               [](unsigned char c){ return std::tolower(c); });
        if (csr == "1" || csr_lower == "true" || csr_lower == "on")
        {
            warn_deprecated_value("algo.csr", csr, "Ultrarelativistic", ablastr::warn_manager::WarnPriority::medium);
            return CSR_Algo::Ultrarelativistic;
        }
        if (csr == "0" || csr_lower == "off")
        {
            warn_deprecated_value("algo.csr", csr, "false", ablastr::warn_manager::WarnPriority::medium);
            return CSR_Algo::False;
        }

        if (csr_lower == "false")
        {
            return CSR_Algo::False;
        }
        else if (csr == "SteadyState")
        {
            return CSR_Algo::SteadyState;
        }
        else if (csr == "Ultrarelativistic")
        {
            return CSR_Algo::Ultrarelativistic;
        }
        else
        {
            throw std::runtime_error("algo.csr = " + csr + " is not a valid option");
        }
    }

    std::string
    to_string (CSR_Algo csra)
    {
        std::string const str = amrex::getEnumNameString(csra);

        // strip True_ prefix, which we only added because var names / enum member names
        // cannot start with a number
        std::string const true_prefix = "True_";
        if (str.find(true_prefix) == 0)
        {
            return str.substr(true_prefix.length());
        }

        return str;
    }


} // namespace impactx
