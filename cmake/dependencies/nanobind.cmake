function(find_nanobind)
    if(COMMAND nanobind_add_module)
        message(STATUS "nanobind CMake helpers already imported")
    elseif(ImpactX_nanobind_src)
        message(STATUS "Compiling local nanobind ...")
        message(STATUS "nanobind source path: ${ImpactX_nanobind_src}")
        if(NOT IS_DIRECTORY ${ImpactX_nanobind_src})
            message(FATAL_ERROR "Specified directory ImpactX_nanobind_src='${ImpactX_nanobind_src}' does not exist!")
        endif()
    elseif(ImpactX_nanobind_internal)
        message(STATUS "Downloading nanobind ...")
        message(STATUS "nanobind repository: ${ImpactX_nanobind_repo} (${ImpactX_nanobind_branch})")
        include(FetchContent)
    endif()

    if(COMMAND nanobind_add_module)
        # The helpers were provided by a parent project.
    elseif(ImpactX_nanobind_internal OR ImpactX_nanobind_src)
        set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)

        if(ImpactX_nanobind_src)
            add_subdirectory(${ImpactX_nanobind_src} _deps/localnanobind-build/)
        else()
            FetchContent_Declare(fetchednanobind
                GIT_REPOSITORY ${ImpactX_nanobind_repo}
                GIT_TAG        ${ImpactX_nanobind_branch}
                GIT_SUBMODULES_RECURSE TRUE
                BUILD_IN_SOURCE 0
            )
            FetchContent_MakeAvailable(fetchednanobind)

            # advanced fetch options
            mark_as_advanced(FETCHCONTENT_BASE_DIR)
            mark_as_advanced(FETCHCONTENT_FULLY_DISCONNECTED)
            mark_as_advanced(FETCHCONTENT_QUIET)
            mark_as_advanced(FETCHCONTENT_SOURCE_DIR_FETCHEDnanobind)
            mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED)
            mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED_FETCHEDnanobind)
        endif()
    else()
        find_package(nanobind 3.1.0 CONFIG REQUIRED)
        message(STATUS "nanobind: Found version '${nanobind_VERSION}'")
    endif()
endfunction()

# local source-tree
set(ImpactX_nanobind_src ""
    CACHE PATH
    "Local path to nanobind source directory (preferred if set)")

# Git fetcher
option(ImpactX_nanobind_internal "Download & build nanobind" ON)
set(ImpactX_nanobind_repo "https://github.com/wjakob/nanobind.git"
    CACHE STRING
    "Repository URI to pull and build nanobind from if(ImpactX_nanobind_internal)")
set(ImpactX_nanobind_branch "v3.1.0"
    CACHE STRING
    "Repository branch for ImpactX_nanobind_repo if(ImpactX_nanobind_internal)")

find_nanobind()
