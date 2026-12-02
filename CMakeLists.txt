cmake_minimum_required(VERSION 3.21)
project(libgebt LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ==============================================================================
# Position independent code + shared library support
# ==============================================================================
# The reserved C ABI (include/gebt/api/interface.hpp) and any future Python/Julia
# binding need a shared object. PIC is also required when static TPLs (e.g. the
# vendored libyaml-cpp.a) are linked into libgebt.so. Both settings apply before
# any target is created.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
option(BUILD_SHARED_LIBS "Build libgebt as a shared library (libgebt.so)" OFF)

# ==============================================================================
# Vendored third-party dependencies
# ==============================================================================
# The repo-local dependency prefix is /home/yhr/BYU/build/install, produced by the
# superbuild in /home/yhr/BYU/CMakeLists.txt (see /home/yhr/BYU/install/SOURCES.md
# for provenance). It can be supplied in three equivalent ways:
#   -DKYNEMA_DEPS_ROOT=/home/yhr/BYU/build/install
#   -DCMAKE_PREFIX_PATH=/home/yhr/BYU/build/install
# or by exporting either as an environment variable.
# When neither is given, ../../build/install is used if it exists (the documented
# directory contract puts the superbuild one level above this project).
#
# Every dependency below is OPTIONAL: if it cannot be found, libgebt falls back
# to the pure-Eigen build, which is the pre-existing behaviour.
#   -DKYNEMA_USE_KOKKOS=OFF    force the pure-Eigen fallback
#   -DKYNEMA_USE_YAMLCPP=OFF   force the yaml-cpp fallback
#   -DKYNEMA_DEPS_ROOT=OFF     disable the automatic sibling-prefix default, so
#                              the build sees ONLY whatever CMAKE_PREFIX_PATH /
#                              the installed system provides (used to verify the
#                              pure-Eigen fallback).
# ==============================================================================
option(KYNEMA_USE_KOKKOS  "Use Kokkos/Kokkos-Kernels if findable"  ON)
option(KYNEMA_USE_YAMLCPP "Use yaml-cpp if findable"               ON)

if(KYNEMA_DEPS_ROOT STREQUAL "OFF")
  message(STATUS "libgebt: KYNEMA_DEPS_ROOT=OFF - automatic sibling prefix disabled")
elseif(KYNEMA_DEPS_ROOT)
  get_filename_component(KYNEMA_DEPS_ROOT "${KYNEMA_DEPS_ROOT}" ABSOLUTE)
  # Highest priority: prepend so it wins over ambient CMAKE_PREFIX_PATH entries.
  list(PREPEND CMAKE_PREFIX_PATH "${KYNEMA_DEPS_ROOT}")
  message(STATUS "libgebt: KYNEMA_DEPS_ROOT = ${KYNEMA_DEPS_ROOT}")
else()
  get_filename_component(_gebt_sibling_deps
    "${CMAKE_CURRENT_SOURCE_DIR}/../../build/install" ABSOLUTE)
  if(EXISTS "${_gebt_sibling_deps}")
    set(KYNEMA_DEPS_ROOT "${_gebt_sibling_deps}")
    list(PREPEND CMAKE_PREFIX_PATH "${KYNEMA_DEPS_ROOT}")
    message(STATUS "libgebt: defaulting KYNEMA_DEPS_ROOT to ${KYNEMA_DEPS_ROOT}")
  endif()
endif()

# ------------------------------------------------------------------------------
# Eigen -- required. Header-only.
# ------------------------------------------------------------------------------
# NO version argument is passed to find_package on purpose. Both Eigen 3.x (e.g.
# a system 3.4.0) and the vendored 5.0.1 must be accepted, and there is no single
# version spec that does it:
#
#   * "find_package(Eigen3 3.3)" gives an upper bound of 4.0.0.0, so it REJECTS
#     the vendored 5.0.1 (5.0.1 >= 4.0.0.0).
#   * "find_package(Eigen3 3.3...<6)" is rejected by the LEGACY
#     Eigen3ConfigVersion.cmake shipped with Eigen 3.4.0: for a version range
#     that template requires both endpoints to share the current major version,
#     so an upper bound of 6 makes 3.4.0 report itself incompatible. (Eigen 5.0.1
#     ships the newer range-aware template, which is why the range appeared to
#     work when only the vendored copy was visible.)
#   * "find_package(Eigen3 5)" hard-requires the vendored major version and
#     breaks the pure-Eigen fallback on any system with Eigen 3.x.
#
# So: find it unversioned, then enforce the real minimum ourselves.
find_package(Eigen3 REQUIRED NO_MODULE)
if(Eigen3_VERSION AND Eigen3_VERSION VERSION_LESS 3.3)
  message(FATAL_ERROR "libgebt requires Eigen 3.3 or newer (found ${Eigen3_VERSION})")
endif()
message(STATUS "libgebt: Eigen3 ${Eigen3_VERSION} (${Eigen3_DIR})")

# Some distros install Eigen under /usr/include/eigen3 without exporting it through
# the imported target; add the include dir explicitly so plain g++ and CMake agree.
get_target_property(_eigen_inc Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
if(NOT _eigen_inc)
  set(_eigen_inc /usr/include/eigen3)
endif()

# ------------------------------------------------------------------------------
# Optional: Kokkos (+ Kokkos-Kernels)
# ------------------------------------------------------------------------------
set(KYNEMA_HAVE_KOKKOS OFF)
if(KYNEMA_USE_KOKKOS)
  find_package(Kokkos 4.0 QUIET)
  if(Kokkos_FOUND)
    set(KYNEMA_HAVE_KOKKOS ON)
    message(STATUS "libgebt: Kokkos ${Kokkos_VERSION} devices=[${Kokkos_DEVICES}] (${Kokkos_DIR})")
    # Kokkos-Kernels is optional even when Kokkos is present.
    find_package(KokkosKernels 4.0 QUIET)
    if(KokkosKernels_FOUND)
      set(KYNEMA_HAVE_KOKKOS_KERNELS ON)
      message(STATUS "libgebt: KokkosKernels ${KokkosKernels_VERSION} (${KokkosKernels_DIR})")
    else()
      message(STATUS "libgebt: KokkosKernels not found - Kokkos core only")
    endif()
  else()
    message(STATUS "libgebt: Kokkos not found - pure-Eigen fallback")
  endif()
else()
  message(STATUS "libgebt: KYNEMA_USE_KOKKOS=OFF - pure-Eigen fallback")
endif()

# ------------------------------------------------------------------------------
# Optional: yaml-cpp
# ------------------------------------------------------------------------------
set(KYNEMA_HAVE_YAMLCPP OFF)
if(KYNEMA_USE_YAMLCPP)
  find_package(yaml-cpp 0.7 QUIET)
  if(yaml-cpp_FOUND)
    set(KYNEMA_HAVE_YAMLCPP ON)
    message(STATUS "libgebt: yaml-cpp ${yaml-cpp_VERSION} (${yaml-cpp_DIR})")
  else()
    message(STATUS "libgebt: yaml-cpp not found - fallback")
  endif()
else()
  message(STATUS "libgebt: KYNEMA_USE_YAMLCPP=OFF - fallback")
endif()

# ==============================================================================
# libgebt
# ==============================================================================
add_library(gebt
  src/api/builders.cpp
  src/api/c_api.cpp
  src/api/inputs.cpp
  src/api/interface.cpp
  src/api/internal.cpp
  src/api/node_data.cpp
  src/math/quaternion.cpp
  src/math/quadrature.cpp
  src/model/model.cpp
  src/model/sparsity.cpp
  src/state/state.cpp
  src/state/integrator.cpp
  src/elements/beams.cpp
  src/system/beam_kernels.cpp
  src/system/mass_kernels.cpp
  src/system/spring_kernels.cpp
  src/solver/assembler.cpp
  src/solver/constraints.cpp
  src/step/step.cpp
)
target_include_directories(gebt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include ${_eigen_inc})
target_link_libraries(gebt PUBLIC Eigen3::Eigen)
target_compile_options(gebt PRIVATE -Wall -Wextra -Wno-unused-parameter)

# PIC on the target itself too, independent of any directory-level setting, so
# that libgebt.so can be produced even if a parent project turns PIC off.
set_target_properties(gebt PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Feature macros + optional dependencies. Nothing in src/ is migrated to Kokkos
# yet (that is a later task); these only make the dependency available and
# announce it to the code via a preprocessor symbol.
if(KYNEMA_HAVE_KOKKOS)
  target_link_libraries(gebt PUBLIC Kokkos::kokkos)
  target_compile_definitions(gebt PUBLIC KYNEMA_HAVE_KOKKOS=1)
endif()

if(KYNEMA_HAVE_KOKKOS_KERNELS)
  target_link_libraries(gebt PUBLIC Kokkos::kokkoskernels)
  target_compile_definitions(gebt PUBLIC KYNEMA_HAVE_KOKKOS_KERNELS=1)
endif()

if(KYNEMA_HAVE_YAMLCPP)
  target_link_libraries(gebt PUBLIC yaml-cpp::yaml-cpp)
  target_compile_definitions(gebt PUBLIC KYNEMA_HAVE_YAML_CPP=1)
endif()

if(BUILD_SHARED_LIBS)
  set(_gebt_lib_kind "libgebt.so")
else()
  set(_gebt_lib_kind "libgebt.a")
endif()
message(STATUS "libgebt: BUILD_SHARED_LIBS=${BUILD_SHARED_LIBS} => ${_gebt_lib_kind}")

# ------------------------------------------------------------------------------
# Optional: keep DT_NEEDED entries for the vendored TPLs even when no symbol from
# them is referenced yet.
# ------------------------------------------------------------------------------
# The GNU linker defaults to --as-needed on this platform, so because no code in
# src/ calls into Kokkos or yaml-cpp yet, those libraries appear on the link line
# but are dropped from libgebt.so's DT_NEEDED list (`ldd` then shows nothing
# vendored). That is correct behaviour, not a broken link; it stops mattering once
# the kernels are migrated to Kokkos. Enable this option when you want
# `ldd libgebt.so` to show the vendored dependencies directly.
option(KYNEMA_FORCE_TPL_NEEDED
       "Link TPLs with --no-as-needed so they appear in ldd even if unused" OFF)
if(KYNEMA_FORCE_TPL_NEEDED)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_link_options(gebt PUBLIC "-Wl,--no-as-needed")
    message(STATUS "libgebt: --no-as-needed enabled (TPLs forced into DT_NEEDED)")
  else()
    message(WARNING "KYNEMA_FORCE_TPL_NEEDED is only implemented for GNU/Clang")
  endif()
endif()

# ==============================================================================
# Tests (unchanged)
# ==============================================================================
enable_testing()
add_executable(gebt_smoke tests/smoke.cpp)
target_link_libraries(gebt_smoke PRIVATE gebt)
add_test(NAME smoke COMMAND gebt_smoke)

add_executable(gebt_cantilever tests/cantilever.cpp)
target_link_libraries(gebt_cantilever PRIVATE gebt)
add_test(NAME cantilever COMMAND gebt_cantilever)

add_executable(gebt_kernels tests/kernels.cpp)
target_link_libraries(gebt_kernels PRIVATE gebt)
add_test(NAME kernels COMMAND gebt_kernels)

add_executable(gebt_constraint_output tests/constraint_output.cpp)
target_link_libraries(gebt_constraint_output PRIVATE gebt)
add_test(NAME constraint_output COMMAND gebt_constraint_output)

add_executable(gebt_uniform_aero tests/uniform_aero_load.cpp)
target_link_libraries(gebt_uniform_aero PRIVATE gebt)
add_test(NAME uniform_aero_load COMMAND gebt_uniform_aero)

add_executable(gebt_pitch_static tests/prescribed_pitch_static.cpp)
target_link_libraries(gebt_pitch_static PRIVATE gebt)
add_test(NAME prescribed_pitch_static COMMAND gebt_pitch_static)

add_executable(gebt_joint_rank tests/joint_rank_rule.cpp)
target_link_libraries(gebt_joint_rank PRIVATE gebt)
add_test(NAME joint_rank_rule COMMAND gebt_joint_rank)

add_executable(gebt_bearing_chain tests/bearing_chain.cpp)
target_link_libraries(gebt_bearing_chain PRIVATE gebt)
add_test(NAME bearing_chain COMMAND gebt_bearing_chain)

add_executable(gebt_hub_multi tests/hub_multi_blade.cpp)
target_link_libraries(gebt_hub_multi PRIVATE gebt)
add_test(NAME hub_multi_blade COMMAND gebt_hub_multi)

add_executable(gebt_revolute tests/revolute_joint.cpp)
target_link_libraries(gebt_revolute PRIVATE gebt)
add_test(NAME revolute_joint COMMAND gebt_revolute)

add_executable(gebt_static_bisection tests/static_load_bisection.cpp)
target_link_libraries(gebt_static_bisection PRIVATE gebt)
add_test(NAME static_load_bisection COMMAND gebt_static_bisection)

add_executable(gebt_two_beam_joint tests/two_beam_joint.cpp)
target_link_libraries(gebt_two_beam_joint PRIVATE gebt)
add_test(NAME two_beam_joint COMMAND gebt_two_beam_joint)

add_executable(gebt_twisted tests/twisted_bending.cpp)
target_link_libraries(gebt_twisted PRIVATE gebt)
add_test(NAME twisted_bending COMMAND gebt_twisted)

add_executable(gebt_curved tests/curved_bending.cpp)
target_link_libraries(gebt_curved PRIVATE gebt)
add_test(NAME curved_bending COMMAND gebt_curved)

# IEA-15-240-RWT blade from the windIO definition (kynema Dynamic_Iea15MwBladeBending): non-uniform
# sections + segmented quadrature, geometry dumped from kynema's own builder into xval/data/.
add_executable(gebt_xval_iea15mw tests/xval_iea15mw.cpp)
target_link_libraries(gebt_xval_iea15mw PRIVATE gebt)
target_compile_definitions(gebt_xval_iea15mw PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_iea15mw COMMAND gebt_xval_iea15mw)

# Stiffness-proportional damping (kynema DynamicBeamTest.Damping): mode-shape initial velocity from
# ExtractSystemMatrices + log-decrement check + step-by-step comparison with kynema.
add_executable(gebt_xval_beam_damping tests/xval_beam_damping.cpp)
target_link_libraries(gebt_xval_beam_damping PRIVATE gebt)
target_compile_definitions(gebt_xval_beam_damping PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_beam_damping COMMAND gebt_xval_beam_damping)

# Heavy-top regression variant (kynema HeavyTopTest.FinalState): same body, short/fast run.
add_executable(gebt_xval_heavy_top_regression tests/xval_heavy_top_regression.cpp)
target_link_libraries(gebt_xval_heavy_top_regression PRIVATE gebt)
target_compile_definitions(gebt_xval_heavy_top_regression PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_heavy_top_regression COMMAND gebt_xval_heavy_top_regression)

# Spring-mass oscillator (kynema SpringMassSystemTest): spring element + mass element.
add_executable(gebt_xval_spring_mass tests/xval_spring_mass.cpp)
target_link_libraries(gebt_xval_spring_mass PRIVATE gebt)
target_compile_definitions(gebt_xval_spring_mass PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_spring_mass COMMAND gebt_xval_spring_mass)

# Heavy top under gravity with a 3-row spherical joint (kynema Dynamic_HeavyTopSpinningUnderGravity).
add_executable(gebt_xval_heavy_top tests/xval_heavy_top.cpp)
target_link_libraries(gebt_xval_heavy_top PRIVATE gebt)
target_compile_definitions(gebt_xval_heavy_top PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_heavy_top COMMAND gebt_xval_heavy_top)

# External nodal load on a mass element (kynema MassesTest.ExternalForce), 1000 steps.
add_executable(gebt_xval_mass_force tests/xval_mass_force.cpp)
target_link_libraries(gebt_xval_mass_force PRIVATE gebt)
target_compile_definitions(gebt_xval_mass_force PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_mass_force COMMAND gebt_xval_mass_force)

# Point-mass element (kynema PrecessionTest.FinalRotation): free rigid body, 500 steps.
add_executable(gebt_xval_precession tests/xval_precession.cpp)
target_link_libraries(gebt_xval_precession PRIVATE gebt)
target_compile_definitions(gebt_xval_precession PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_precession COMMAND gebt_xval_precession)

# Cross-validation against kynema-fmb itself. `dynamic_composite` above checks the port against
# BeamDyn's published values with a 20% tolerance, which a systematically wrong port can still
# pass; this one runs the same case through both libraries and compares the whole 200-step
# trajectory under the mixed criterion recorded in the golden header
# (|libgebt - kynema| <= atol + rtol*|kynema|). The golden is generated from kynema-fmb's public
# interface API; see xval/README.md for provenance and regeneration.
# Rotating beam (kynema RotatingBeamTest.StepConvergence): prescribed root rotation, dynamic,
# 10 steps. First cross-validated case that drives the constraint/tangent path for a moving root.
add_executable(gebt_xval_rotating_beam tests/xval_rotating_beam.cpp)
target_link_libraries(gebt_xval_rotating_beam PRIVATE gebt)
target_compile_definitions(gebt_xval_rotating_beam PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_rotating_beam COMMAND gebt_xval_rotating_beam)

# Generator torque through a revolute joint (kynema RotatingBeamTest.GeneratorTorque_Tilt0).
add_executable(gebt_xval_generator_torque tests/xval_generator_torque.cpp)
target_link_libraries(gebt_xval_generator_torque PRIVATE gebt)
target_compile_definitions(gebt_xval_generator_torque PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_generator_torque COMMAND gebt_xval_generator_torque)

# Massless hub carrying the beam through a rigid joint (kynema MasslessConstraints).
add_executable(gebt_xval_massless tests/xval_massless.cpp)
target_link_libraries(gebt_xval_massless PRIVATE gebt)
target_compile_definitions(gebt_xval_massless PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_massless COMMAND gebt_xval_massless)

# Rotation control on a fixed hub (kynema RotatingBeamTest.RotationControlConstraint).
add_executable(gebt_xval_rotation_control tests/xval_rotation_control.cpp)
target_link_libraries(gebt_xval_rotation_control PRIVATE gebt)
target_compile_definitions(gebt_xval_rotation_control PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_rotation_control COMMAND gebt_xval_rotation_control)

# Revolute joint with a zero axis (kynema RotatingBeamTest.RevoluteJointConstraint): exercises
# the kynema zero-axis -> normalized-X0 fallback end to end.
add_executable(gebt_xval_revolute_joint tests/xval_revolute_joint.cpp)
target_link_libraries(gebt_xval_revolute_joint PRIVATE gebt)
target_compile_definitions(gebt_xval_revolute_joint PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_revolute_joint COMMAND gebt_xval_revolute_joint)

# Compound rotation control (kynema RotatingBeamTest.CompoundRotationControlConstraint): the
# commanded pitch and the prescribed azimuth on the hub do not commute, so this fails if the
# RotationControl composition order is wrong.
add_executable(gebt_xval_compound_rotation tests/xval_compound_rotation.cpp)
target_link_libraries(gebt_xval_compound_rotation PRIVATE gebt)
target_compile_definitions(gebt_xval_compound_rotation PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_compound_rotation COMMAND gebt_xval_compound_rotation)

add_executable(gebt_xval_dynamic_composite tests/xval_dynamic_composite.cpp)
target_link_libraries(gebt_xval_dynamic_composite PRIVATE gebt)
target_compile_definitions(gebt_xval_dynamic_composite PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME xval_dynamic_composite COMMAND gebt_xval_dynamic_composite)

add_executable(gebt_api_constraints tests/api_constraints.cpp)
target_link_libraries(gebt_api_constraints PRIVATE gebt)
add_test(NAME api_constraints COMMAND gebt_api_constraints)

# v1.1 facade acceptance: initial-condition decomposition, standalone nodes, mass/spring elements
# and RotationControl, each compared against the equivalent low-level model.
add_executable(gebt_api_elements tests/api_elements.cpp)
target_link_libraries(gebt_api_elements PRIVATE gebt)
add_test(NAME api_elements COMMAND gebt_api_elements)

# v1.2 facade acceptance: spherical joint (RigidJoint6DOFsTo3DOFs), revolute joint with a torque
# control signal, per-node initial velocity/acceleration, dense structural matrix export, and the
# reference-twist regression -- each compared step by step against the equivalent low-level model.
add_executable(gebt_api_v12 tests/api_v12.cpp)
target_link_libraries(gebt_api_v12 PRIVATE gebt)
add_test(NAME api_v12 COMMAND gebt_api_v12)

# v1.3 facade acceptance: the explicit geometry entry point. The caller supplies the final node
# discretisation and quadrature (the seam a Python/Julia YAML translation hands over), so the
# builder must skip the reference-line fit / root placement / section refinement / quadrature
# generator and use the data verbatim. Checked against the fitted entry point, against a hand-built
# low-level Model, and against a pre-rotated reference-twist model.
add_executable(gebt_api_explicit tests/api_explicit.cpp)
target_link_libraries(gebt_api_explicit PRIVATE gebt)
add_test(NAME api_explicit COMMAND gebt_api_explicit)

# C ABI acceptance tests (include/gebt/gebt_c.h): the same dynamic_composite golden through the C
# ABI, plus the error-code / handle-semantics contract.
add_executable(gebt_capi_single_beam tests/capi_single_beam.cpp)
target_link_libraries(gebt_capi_single_beam PRIVATE gebt)
target_compile_definitions(gebt_capi_single_beam PRIVATE
    GEBT_XVAL_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/xval/golden")
add_test(NAME capi_single_beam COMMAND gebt_capi_single_beam)

add_executable(gebt_capi_contract tests/capi_contract.cpp)
target_link_libraries(gebt_capi_contract PRIVATE gebt)
add_test(NAME capi_contract COMMAND gebt_capi_contract)

# C ABI v1.1 additions: standalone nodes, mass/spring elements, RotationControl and the
# initial-condition flag, each compared step by step against the same model built through the C++
# facade in the test.
add_executable(gebt_capi_elements tests/capi_elements.cpp)
target_link_libraries(gebt_capi_elements PRIVATE gebt)
add_test(NAME capi_elements COMMAND gebt_capi_elements)

# C ABI v1.2 additions: spherical joint (kind 5), revolute-joint torque (kind 6), reference twist
# arrays, structural matrix export and per-node initial velocity/acceleration, each compared with
# the equivalent model built through the C++ facade.
add_executable(gebt_capi_v12 tests/capi_v12.cpp)
target_link_libraries(gebt_capi_v12 PRIVATE gebt)
add_test(NAME capi_v12 COMMAND gebt_capi_v12)

# C ABI v1.3 addition: explicit geometry. gebt_beam_input gains nodes/n_nodes and
# quadrature/n_quadrature (384 -> 416 B) plus the gebt_quadrature_point value type; the test builds
# the same discretisation through the C ABI and the C++ facade explicit entry point, and through the
# C ABI explicit and fitted paths, and compares them step by step.
add_executable(gebt_capi_v13 tests/capi_v13.cpp)
target_link_libraries(gebt_capi_v13 PRIVATE gebt)
add_test(NAME capi_v13 COMMAND gebt_capi_v13)

# The C header must compile as plain C11 (it is the only C-facing header in the project, and the
# project itself is C++-only, so this test is what keeps it honest).
find_program(GEBT_C_COMPILER NAMES gcc cc clang)
if(GEBT_C_COMPILER)
  add_test(NAME capi_header_c11
           COMMAND ${GEBT_C_COMPILER} -std=c11 -fsyntax-only -Wall -Wextra
                   -I${CMAKE_CURRENT_SOURCE_DIR}/include
                   -x c ${CMAKE_CURRENT_SOURCE_DIR}/include/gebt/gebt_c.h)
else()
  message(STATUS "libgebt: no C compiler found - capi_header_c11 test skipped")
endif()

add_executable(gebt_composite tests/composite_bending.cpp)
target_link_libraries(gebt_composite PRIVATE gebt)
add_test(NAME composite_bending COMMAND gebt_composite)

add_executable(gebt_rollup tests/rollup.cpp)
target_link_libraries(gebt_rollup PRIVATE gebt)
add_test(NAME rollup COMMAND gebt_rollup)

add_executable(gebt_constraint_jacobian tests/constraint_jacobian.cpp)
target_link_libraries(gebt_constraint_jacobian PRIVATE gebt)
add_test(NAME constraint_jacobian COMMAND gebt_constraint_jacobian)

add_executable(gebt_model_check tests/model_check.cpp)
target_link_libraries(gebt_model_check PRIVATE gebt)
add_test(NAME model_check COMMAND gebt_model_check)

# Cross-language parity dump for the Python API mirror (bindings/python/tests/test_parity.py):
# rebuilds each mirrored case through the gebt::api facade and prints the final state in exactly
# the CaseRun.to_text() format.  NOT a ctest: the Python parity test builds and invokes it.
add_executable(gebt_state_dump tests/state_dump.cpp)
target_link_libraries(gebt_state_dump PRIVATE gebt)

# ==============================================================================
# Build summary
# ==============================================================================
message(STATUS "----------------------------------------------------------------")
message(STATUS "libgebt configuration summary")
message(STATUS "  Eigen3           : ${Eigen3_VERSION}")
message(STATUS "  Kokkos           : ${KYNEMA_HAVE_KOKKOS}")
message(STATUS "  KokkosKernels    : ${KYNEMA_HAVE_KOKKOS_KERNELS}")
message(STATUS "  yaml-cpp         : ${KYNEMA_HAVE_YAMLCPP}")
message(STATUS "  BUILD_SHARED_LIBS: ${BUILD_SHARED_LIBS}")
message(STATUS "  PIC              : ${CMAKE_POSITION_INDEPENDENT_CODE}")
message(STATUS "----------------------------------------------------------------")
