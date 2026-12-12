function(find_clad)
    # clad is a plugin of the compiler, and loads into LLVM's Clang only
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        message(FATAL_ERROR "ImpactX_CLAD=ON needs ImpactX compiled with Clang "
            "(clad is a Clang plugin; Apple's Clang does not load plugins), "
            "not ${CMAKE_CXX_COMPILER_ID}")
    endif()

    if(ImpactX_clad_src)
        message(STATUS "Compiling local clad ...")
        message(STATUS "clad source path: ${ImpactX_clad_src}")
        if(NOT IS_DIRECTORY ${ImpactX_clad_src})
            message(FATAL_ERROR "Specified directory ImpactX_clad_src='${ImpactX_clad_src}' does not exist!")
        endif()
    elseif(ImpactX_clad_internal)
        message(STATUS "Downloading clad ...")
        message(STATUS "clad repository: ${ImpactX_clad_repo} (${ImpactX_clad_branch})")
        include(FetchContent)
    endif()

    # clad is a plugin of the compiler: it builds against the clang that
    # compiles ImpactX, and is found for that clang only
    if(ImpactX_clad_internal OR ImpactX_clad_src)
        set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)

        if(ImpactX_clad_src)
            add_subdirectory(${ImpactX_clad_src} _deps/localclad-build/)
        else()
            FetchContent_Declare(fetchedclad
                GIT_REPOSITORY ${ImpactX_clad_repo}
                GIT_TAG        ${ImpactX_clad_branch}
                BUILD_IN_SOURCE 0
            )
            FetchContent_MakeAvailable(fetchedclad)

            # advanced fetch options
            mark_as_advanced(FETCHCONTENT_BASE_DIR)
            mark_as_advanced(FETCHCONTENT_FULLY_DISCONNECTED)
            mark_as_advanced(FETCHCONTENT_QUIET)
            mark_as_advanced(FETCHCONTENT_SOURCE_DIR_FETCHEDCLAD)
            mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED)
            mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED_FETCHEDCLAD)
        endif()
    else()
        find_package(Clad 2.6 CONFIG REQUIRED)
        message(STATUS "clad: Found version '${Clad_VERSION}'")
    endif()
endfunction()

# local source-tree
set(ImpactX_clad_src ""
    CACHE PATH
    "Local path to clad source directory (preferred if set)")

# Git fetcher
option(ImpactX_clad_internal "Download & build clad" ON)
set(ImpactX_clad_repo "https://github.com/vgvassilev/clad.git"
    CACHE STRING
    "Repository URI to pull and build clad from if(ImpactX_clad_internal)")
set(ImpactX_clad_branch "58624a0c4c25c2b738fe6cfe140a4b6e2c14d52d"
    CACHE STRING
    "Repository branch for ImpactX_clad_repo if(ImpactX_clad_internal)")

find_clad()
