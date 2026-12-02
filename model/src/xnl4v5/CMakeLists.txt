# Xnl library of G. Ph. van Vledder (WRT exact nonlinear interactions, NL2),
# translated to C++ (GurboQuad version 5.03), kept as a separate library.
# Public interface: xnl4v5.h (class xnl4v5::Xnl), C interface for host models
# in Fortran or C: xnl4v5_capi.h (used by w3snl2md.F90 of WAVEWATCH III).
# The NetCDF grid files (XNL4V5_HAVE_NETCDF) are set in the parent
# CMakeLists.txt, where NetCDF is found.
add_library(xnl4v5_lib STATIC xnl4v5.cpp xnl4v5_control.cpp
            xnl4v5_capi.cpp xnl4v5_format.cpp xnl4v5_kernel.cpp
            xnl4v5_physics.cpp xnl4v5_grid.cpp xnl4v5_main.cpp
            xnl4v5_config.cpp xnl4v5_init.cpp xnl4v5_report.cpp
            xnl4v5_quad.cpp xnl4v5_io.cpp)
set_target_properties(xnl4v5_lib PROPERTIES OUTPUT_NAME "xnl4v5")
set_target_properties(xnl4v5_lib PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)
# Headers of the library for C++ users (xnl4v5.h) within the build
target_include_directories(xnl4v5_lib PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)
