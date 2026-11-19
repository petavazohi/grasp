# Build the authors' phase MPI sources as a separate executable.
# The source inventory follows the existing phase MPI target.
get_target_property(_phase_sources rtransition_phase_mpi SOURCES)
foreach(_source IN LISTS _phase_sources)
    get_filename_component(_source_name "${_source}" NAME)
    list(APPEND _phase_orig_sources "${CMAKE_CURRENT_SOURCE_DIR}/${_source_name}")
endforeach()

add_executable(rtransition_phase_orig_mpi ${_phase_orig_sources})
target_link_libraries_Fortran(rtransition_phase_orig_mpi PUBLIC mcp90 dvd90 rang90 mpiu90 9290 mod)
install(TARGETS rtransition_phase_orig_mpi DESTINATION bin/)
