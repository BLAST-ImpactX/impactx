/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell, Ji Qiang
 * License: BSD-3-Clause-LBNL
 */
#include "InitAMReX.H"

#include "initialization/InitParser.H"

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>

#if defined(AMREX_USE_MPI)
#   include <mpi.h>
#else
#   include <AMReX_ccse-mpi.H>
using amrex::mpidatatypes::MPI_COMM_WORLD;
#endif


namespace impactx::initialization
{
namespace
{
    /** Is AMReX currently initialized, and was it initialized by ImpactX? */
    bool owns_amrex = false;
}

    void
    default_init_AMReX (int argc, char* argv[])
    {
        if (!amrex::Initialized())
        {
            bool const build_parm_parse = true;
            amrex::Initialize(
                    argc,
                    argv,
                    build_parm_parse,
                    MPI_COMM_WORLD,
                    impactx::initialization::overwrite_amrex_parser_defaults
            );

            // Reset in a callback, because others can finalize our AMReX, too. If they then
            // initialize AMReX again, that one is not ours.
            owns_amrex = true;
            amrex::ExecOnFinalize([]() { owns_amrex = false; });
        }
    }

    void
    default_init_AMReX ()
    {
        default_init_AMReX(0, nullptr);
    }

    void
    default_finalize_AMReX ()
    {
        if (owns_amrex)
        {
            amrex::Finalize();
        }
    }
} // namespace impactx::initialization
