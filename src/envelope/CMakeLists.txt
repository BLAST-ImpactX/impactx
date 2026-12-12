add_subdirectory(spacecharge)

target_sources(lib
  PRIVATE
    EnvelopeMatch.cpp
)

# With clad, this one source is compiled with the plugin, which generates the
# gradient of the matching objective into it; the rest of the library never
# sees the plugin and stays in the unity batch.  Without clad, the source still
# builds, and envelope_match_fodo offers the value only.
# -fno-numerical-diff-fallback: a function clad cannot differentiate gets a
# zero derivative and a warning, not a silent numerical-differentiation
# fallback; the test's finite-difference check is what catches it.
if(ImpactX_CLAD)
    enable_clad_for_target(lib SOURCES EnvelopeMatch.cpp)
    set_property(SOURCE EnvelopeMatch.cpp TARGET_DIRECTORY lib APPEND PROPERTY
        COMPILE_DEFINITIONS IMPACTX_CLAD)
    set_property(SOURCE EnvelopeMatch.cpp TARGET_DIRECTORY lib APPEND PROPERTY
        COMPILE_OPTIONS -fplugin-arg-clad--fno-numerical-diff-fallback)
endif()
