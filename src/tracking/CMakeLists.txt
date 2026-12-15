target_sources(lib
  PRIVATE
    envelope.cpp
    particles.cpp
    reference.cpp
)

if(ImpactX_ADJOINT)
    target_sources(lib PRIVATE adjoint.cpp)
endif()
