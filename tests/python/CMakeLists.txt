# add pytest tests
#
set(pytest_name pytest.ImpactX)
set(pytest_rundir ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${pytest_name})

#   make a unique run directory
file(MAKE_DIRECTORY ${pytest_rundir})
file(MAKE_DIRECTORY ${pytest_rundir}.dashboard)

#   copy input files
file(COPY ${ImpactX_SOURCE_DIR}/examples
     DESTINATION ${pytest_rundir})

#   run
add_test(NAME ${pytest_name}
    COMMAND ${Python_EXECUTABLE} -m pytest -s -vvvv
        ${ImpactX_SOURCE_DIR}/tests/python
        --ignore=${ImpactX_SOURCE_DIR}/tests/python/dashboard
    WORKING_DIRECTORY ${pytest_rundir}
)

#    run with more than one MPI rank
if(ImpactX_MPI)
    add_test(NAME ${pytest_name}.MPI
        COMMAND ${MPI_TEST_EXE} ${Python_EXECUTABLE} -m pytest -s -vvvv -p no:cacheprovider
            ${ImpactX_SOURCE_DIR}/tests/python/test_lost_particle_collection.py
        WORKING_DIRECTORY ${pytest_rundir}
    )
    # an error on one rank can leave the others waiting
    set_property(TEST ${pytest_name}.MPI PROPERTY TIMEOUT 300)
    set_property(TEST ${pytest_name}.MPI APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=1")
    impactx_test_set_pythonpath(${pytest_name}.MPI)
endif()

#    run dashboard-specific test
set(dashboard_test_name ${pytest_name}.dashboard)
add_test(NAME ${dashboard_test_name}
    COMMAND ${Python_EXECUTABLE} -m pytest -s -vvvv
        ${ImpactX_SOURCE_DIR}/tests/python/dashboard
    WORKING_DIRECTORY ${pytest_rundir}.dashboard
)
set_property(TEST ${dashboard_test_name} PROPERTY LABELS "dashboard")

#   limit threads
set_property(TEST ${pytest_name} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=2")
set_property(TEST ${pytest_name}.dashboard APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=2")

# Save dashboard test screenshots to a known path for CI artifact collection
set_property(TEST ${pytest_name}.dashboard APPEND PROPERTY ENVIRONMENT "IMPACTX_SCREENSHOT_DIR=${pytest_rundir}.dashboard/screenshots")


#   set PYTHONPATH and PATH (for .dll files)
impactx_test_set_pythonpath(${pytest_name})
impactx_test_set_pythonpath(${pytest_name}.dashboard)
