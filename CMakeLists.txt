cmake_minimum_required(VERSION 3.10)

# Default to macOS 14.0 deployment target so Apple Silicon binaries run across Sonoma, Sequoia, Tahoe+
if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "14.0" CACHE STRING "Minimum macOS deployment version" FORCE)
endif()

project(LatticeTriangulation)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Target baseline Apple Silicon (apple-m1) by default on macOS arm64 so packaged binaries
# run without SIGILL across M1, M2, M3, M4, and newer M-series Macs.
option(PORTABLE_APPLE_SILICON "Target baseline Apple Silicon (apple-m1) for universal M-series compatibility" ON)
if(APPLE AND CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64" AND PORTABLE_APPLE_SILICON)
    set(LATTICE_ARCH_FLAG "-mcpu=apple-m1")
else()
    set(LATTICE_ARCH_FLAG "-march=native")
endif()

# Set aggressive optimization flags
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    # For GCC, Clang, and AppleClang
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG ${LATTICE_ARCH_FLAG} -flto=auto -ffast-math -funroll-loops -fstrict-aliasing -w")
    set(CMAKE_C_FLAGS_RELEASE   "-O3 -DNDEBUG ${LATTICE_ARCH_FLAG} -flto=auto -ffast-math -funroll-loops -fstrict-aliasing -w")
    set(CMAKE_EXE_LINKER_FLAGS_RELEASE "-flto=auto ")
elseif(CMAKE_CXX_COMPILER_ID MATCHES "MSVC")
    # For Microsoft Visual C++
    set(CMAKE_CXX_FLAGS_RELEASE "/O2 /Ob2 /DNDEBUG /GL")
    set(CMAKE_C_FLAGS_RELEASE "/O2 /Ob2 /DNDEBUG /GL")
    set(CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS_RELEASE} /LTCG")
endif()

# Make sure to build in Release mode by default
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
endif()

option(ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer for MTM targets" OFF)
if(ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    set(MTM_SANITIZER_COMPILE_FLAGS -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -Wall -Wextra -Wno-unused-parameter)
    set(MTM_SANITIZER_LINK_FLAGS -fsanitize=address,undefined)
else()
    set(MTM_SANITIZER_COMPILE_FLAGS "")
    set(MTM_SANITIZER_LINK_FLAGS "")
endif()

# Find Eigen3 with better compatibility
find_package(Eigen3 3.3 QUIET NO_MODULE)

if(Eigen3_FOUND)
    # Modern Eigen3 - use imported target
    if(TARGET Eigen3::Eigen)
        get_target_property(EIGEN3_INCLUDE_DIR Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
        message(STATUS "Found Eigen3 (modern): ${EIGEN3_INCLUDE_DIR}")
    else()
        message(STATUS "Found Eigen3: ${EIGEN3_INCLUDE_DIR}")
    endif()
else()
    # Fallback: try manual detection
    message(STATUS "Eigen3 not found via find_package, trying manual detection...")
    
    if(APPLE)
        set(EIGEN_SEARCH_PATHS
            "/opt/homebrew/include/eigen3"
            "/usr/local/include/eigen3"
        )
    else()
        set(EIGEN_SEARCH_PATHS
            "/usr/include/eigen3"
            "/usr/local/include/eigen3"
        )
    endif()
    
    foreach(SEARCH_PATH ${EIGEN_SEARCH_PATHS})
        if(EXISTS "${SEARCH_PATH}/Eigen/Core")
            set(EIGEN3_INCLUDE_DIR ${SEARCH_PATH})
            set(Eigen3_FOUND TRUE)
            message(STATUS "Found Eigen3 manually at: ${EIGEN3_INCLUDE_DIR}")
            break()
        endif()
    endforeach()
    
    if(NOT Eigen3_FOUND)
        message(FATAL_ERROR "Eigen3 not found! Install with: brew install eigen")
    endif()
endif()

# Find other required packages
find_package(CGAL REQUIRED)
find_package(Boost REQUIRED)
if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "AppleClang")
    if(EXISTS "/opt/homebrew/opt/libomp/lib/libomp.dylib")
        set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include")
        set(OpenMP_C_LIB_NAMES "omp")
        set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include")
        set(OpenMP_CXX_LIB_NAMES "omp")
        set(OpenMP_omp_LIBRARY "/opt/homebrew/opt/libomp/lib/libomp.dylib")
    endif()
endif()
find_package(OpenMP)

# Find Apple Accelerate framework (macOS only)
set(ACCELERATE_FOUND FALSE)
if(APPLE)
    find_library(ACCELERATE_LIBRARY Accelerate)
    if(ACCELERATE_LIBRARY)
        set(ACCELERATE_FOUND TRUE)
        message(STATUS "Found Apple Accelerate framework: ${ACCELERATE_LIBRARY}")
    else()
        message(WARNING "Apple Accelerate framework not found")
    endif()
endif()

# Option to enable/disable Armadillo support
option(USE_ARMADILLO "Enable Armadillo support" ON)

# Armadillo detection (optional)
set(ARMADILLO_FOUND FALSE)

if(USE_ARMADILLO)
    find_package(Armadillo QUIET)
    
    if(ARMADILLO_FOUND)
        message(STATUS "Found Armadillo: ${ARMADILLO_VERSION_STRING}")
        message(STATUS "Armadillo include dirs: ${ARMADILLO_INCLUDE_DIRS}")
        message(STATUS "Armadillo libraries: ${ARMADILLO_LIBRARIES}")
    else()
        message(WARNING "Armadillo not found via find_package")
        message(WARNING "Try: brew install armadillo")
        message(WARNING "Armadillo support will be disabled")
    endif()
else()
    message(STATUS "Armadillo support manually disabled")
endif()

# Option to enable/disable ARPACK support
option(USE_ARPACK "Enable ARPACK eigenvalue solver support" ON)

# ARPACK detection (optional)
set(ARPACK_FOUND FALSE)
set(ARPACK_LIBRARIES "")
set(ARPACK_INCLUDE_DIRS "")

if(USE_ARPACK)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(ARPACK arpack)
    endif()
    if(ARPACK_FOUND)
        message(STATUS "Found ARPACK via pkg-config")
        message(STATUS "ARPACK include dirs: ${ARPACK_INCLUDE_DIRS}")
        message(STATUS "ARPACK libraries: ${ARPACK_LIBRARIES}")
    else()
        # Try manual detection on macOS
        if(APPLE)
            find_library(ARPACK_LIB arpack PATHS /opt/homebrew/lib /usr/local/lib)
            if(ARPACK_LIB)
                set(ARPACK_LIBRARIES ${ARPACK_LIB})
                set(ARPACK_FOUND TRUE)
                # Check for include directory
                if(EXISTS "/opt/homebrew/include/arpack")
                    set(ARPACK_INCLUDE_DIRS "/opt/homebrew/include/arpack")
                elseif(EXISTS "/usr/local/include/arpack")
                    set(ARPACK_INCLUDE_DIRS "/usr/local/include/arpack")
                endif()
                message(STATUS "Found ARPACK manually: ${ARPACK_LIBRARIES}")
                if(ARPACK_INCLUDE_DIRS)
                    message(STATUS "ARPACK include dirs: ${ARPACK_INCLUDE_DIRS}")
                endif()
            endif()
        endif()
        
        if(NOT ARPACK_FOUND)
            message(WARNING "ARPACK not found")
            message(WARNING "Try: brew install arpack")
            message(WARNING "ARPACK support will be disabled")
        endif()
    endif()
else()
    message(STATUS "ARPACK support manually disabled")
endif()

# Option to enable/disable ITensor support
option(USE_ITENSOR "Enable ITensor support" ON)

# ITensor detection (optional)
set(ITENSOR_FOUND FALSE)
set(ITENSOR_LIBRARIES "")

if(USE_ITENSOR)
    # Set ITensor directory - adjust path as needed
    if(NOT ITENSOR_DIR)
        if(EXISTS "/Users/usalman/programming/itensor/itensor")
            set(ITENSOR_DIR "/Users/usalman/programming/itensor")
        elseif(EXISTS "/Users/usalman/.gemini/antigravity/scratch/deps/itensor/itensor")
            set(ITENSOR_DIR "/Users/usalman/.gemini/antigravity/scratch/deps/itensor")
        else()
            set(ITENSOR_DIR "/Users/usalman/programming/itensor")
        endif()
    endif()
    set(ITENSOR_INCLUDE_DIR "${ITENSOR_DIR}")
    set(ITENSOR_LIB_DIR "${ITENSOR_DIR}/lib")
    
    # The debug library (libitensor-g.a) is much slower (e.g. the ITensor stiffness assembly
    # at 150x150: 65 s instead of 3.7 s); use it only on request: -DITENSOR_DEBUG_LIB=ON
    option(ITENSOR_DEBUG_LIB "Link the ITensor debug library libitensor-g.a" OFF)

    # Check if ITensor directory exists
    if(EXISTS "${ITENSOR_DIR}" AND EXISTS "${ITENSOR_INCLUDE_DIR}/itensor")
        # Check if ITensor library exists (release preferred)
        if(ITENSOR_DEBUG_LIB AND EXISTS "${ITENSOR_LIB_DIR}/libitensor-g.a")
            set(ITENSOR_LIBRARY "${ITENSOR_LIB_DIR}/libitensor-g.a")
            set(ITENSOR_FOUND TRUE)
            message(STATUS "Found ITensor debug library: ${ITENSOR_LIBRARY}")
        elseif(EXISTS "${ITENSOR_LIB_DIR}/libitensor.a")
            set(ITENSOR_LIBRARY "${ITENSOR_LIB_DIR}/libitensor.a")
            set(ITENSOR_FOUND TRUE)
            message(STATUS "Found ITensor release library: ${ITENSOR_LIBRARY}")
        elseif(EXISTS "${ITENSOR_LIB_DIR}/libitensor-g.a")
            set(ITENSOR_LIBRARY "${ITENSOR_LIB_DIR}/libitensor-g.a")
            set(ITENSOR_FOUND TRUE)
            message(WARNING "Only the ITensor debug library was found (slow): ${ITENSOR_LIBRARY}")
        else()
            message(WARNING "ITensor library not found in ${ITENSOR_LIB_DIR}")
            message(WARNING "ITensor support will be disabled")
        endif()
    else()
        message(WARNING "ITensor directory not found at ${ITENSOR_DIR}")
        message(WARNING "ITensor support will be disabled")
    endif()
    
    # Try to find BLAS/LAPACK for ITensor if ITensor was found
    if(ITENSOR_FOUND)
        find_package(BLAS)
        find_package(LAPACK)
        
        # Set up ITensor linking libraries
        set(ITENSOR_LIBRARIES ${ITENSOR_LIBRARY})
        
        # Add BLAS/LAPACK libraries if found (ITensor dependency)
        if(BLAS_FOUND AND LAPACK_FOUND)
            list(APPEND ITENSOR_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
            message(STATUS "Using BLAS/LAPACK for ITensor")
        else()
            # Try to find common BLAS implementations
            find_library(OPENBLAS_LIB openblas)
            find_library(CBLAS_LIB cblas)
            find_library(BLAS_LIB blas)
            
            if(OPENBLAS_LIB)
                list(APPEND ITENSOR_LIBRARIES ${OPENBLAS_LIB})
                message(STATUS "Using OpenBLAS for ITensor: ${OPENBLAS_LIB}")
            elseif(CBLAS_LIB AND BLAS_LIB)
                list(APPEND ITENSOR_LIBRARIES ${CBLAS_LIB} ${BLAS_LIB})
                message(STATUS "Using CBLAS/BLAS for ITensor")
            else()
                message(WARNING "No BLAS/LAPACK found - ITensor may not link properly")
                set(ITENSOR_FOUND FALSE)
                message(WARNING "ITensor support disabled due to missing BLAS/LAPACK")
            endif()
        endif()
    endif()
else()
    message(STATUS "ITensor support manually disabled")
endif()

# Option to enable/disable Spectra support
option(USE_SPECTRA "Enable Spectra eigenvalue solver support" ON)

# Spectra detection (optional, header-only library)
set(SPECTRA_FOUND FALSE)

if(USE_SPECTRA)
    # Set Spectra directory - adjust path as needed
    if(NOT SPECTRA_DIR)
        set(SPECTRA_DIR "/Users/usalman/programming/FEM_2D/factorized/lattice_triangulation/spectra")
    endif()
    set(SPECTRA_INCLUDE_DIR "${SPECTRA_DIR}/include")
    
    # Check if Spectra directory exists
    if(EXISTS "${SPECTRA_INCLUDE_DIR}" AND EXISTS "${SPECTRA_INCLUDE_DIR}/Spectra")
        set(SPECTRA_FOUND TRUE)
        message(STATUS "Found Spectra at: ${SPECTRA_INCLUDE_DIR}")
    elseif(EXISTS "${SPECTRA_DIR}/include/Spectra")
        set(SPECTRA_INCLUDE_DIR "${SPECTRA_DIR}/include")
        set(SPECTRA_FOUND TRUE)
        message(STATUS "Found Spectra at: ${SPECTRA_INCLUDE_DIR}")
    elseif(EXISTS "${SPECTRA_DIR}/Spectra")
        set(SPECTRA_INCLUDE_DIR "${SPECTRA_DIR}")
        set(SPECTRA_FOUND TRUE)
        message(STATUS "Found Spectra at: ${SPECTRA_INCLUDE_DIR}")
    elseif(EXISTS "/opt/homebrew/include/Spectra")
        set(SPECTRA_INCLUDE_DIR "/opt/homebrew/include")
        set(SPECTRA_FOUND TRUE)
        message(STATUS "Found Spectra at: ${SPECTRA_INCLUDE_DIR}")
    else()
        message(WARNING "Spectra directory not found at ${SPECTRA_DIR}")
        message(WARNING "Spectra support will be disabled")
    endif()
else()
    message(STATUS "Spectra support manually disabled")
endif()

# Set ALGLIB directory
if(NOT ALGLIB_DIR)
    if(EXISTS "/Users/usalman/programming/alglib-cpp/src/alglibinternal.cpp")
        set(ALGLIB_DIR "/Users/usalman/programming/alglib-cpp")
    elseif(EXISTS "/Users/usalman/.gemini/antigravity/scratch/deps/alglib-cpp/src/alglibinternal.cpp")
        set(ALGLIB_DIR "/Users/usalman/.gemini/antigravity/scratch/deps/alglib-cpp")
    else()
        set(ALGLIB_DIR "/Users/usalman/programming/alglib-cpp")
    endif()
endif()
include_directories(${ALGLIB_DIR})

# Add ALGLIB source files
set(ALGLIB_SOURCES
    ${ALGLIB_DIR}/src/alglibinternal.cpp
    ${ALGLIB_DIR}/src/alglibmisc.cpp
    ${ALGLIB_DIR}/src/ap.cpp
    ${ALGLIB_DIR}/src/dataanalysis.cpp
    ${ALGLIB_DIR}/src/diffequations.cpp
    ${ALGLIB_DIR}/src/fasttransforms.cpp
    ${ALGLIB_DIR}/src/integration.cpp
    ${ALGLIB_DIR}/src/interpolation.cpp
    ${ALGLIB_DIR}/src/optimization.cpp
    ${ALGLIB_DIR}/src/linalg.cpp
    ${ALGLIB_DIR}/src/solvers.cpp
    ${ALGLIB_DIR}/src/specialfunctions.cpp
    ${ALGLIB_DIR}/src/statistics.cpp
)

# Create ALGLIB library with optimization flags
add_library(alglib STATIC ${ALGLIB_SOURCES})
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(alglib PRIVATE $<$<CONFIG:Release>:-O3;${LATTICE_ARCH_FLAG};-flto;-ffast-math;-fno-finite-math-only>)
    if(ENABLE_SANITIZERS)
        target_compile_options(alglib PRIVATE -O1 -g)
    endif()
endif()

# Include directories
set(INCLUDE_DIRS
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${EIGEN3_INCLUDE_DIR}
    ${CGAL_INCLUDE_DIRS}
    ${Boost_INCLUDE_DIRS}
)

# Add Armadillo include directory if found
if(ARMADILLO_FOUND)
    list(APPEND INCLUDE_DIRS ${ARMADILLO_INCLUDE_DIRS})
endif()

# Add ARPACK include directory if found
if(ARPACK_FOUND AND ARPACK_INCLUDE_DIRS)
    list(APPEND INCLUDE_DIRS ${ARPACK_INCLUDE_DIRS})
endif()

# Add ITensor include directory if found
if(ITENSOR_FOUND)
    list(APPEND INCLUDE_DIRS ${ITENSOR_INCLUDE_DIR})
endif()

# Add Spectra include directory if found
if(SPECTRA_FOUND)
    list(APPEND INCLUDE_DIRS ${SPECTRA_INCLUDE_DIR})
endif()

include_directories(${INCLUDE_DIRS})

# Add OpenMP flags if available
if(OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif()

# Create a library from source files (excluding main.cpp)
set(EXPERIMENT_SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/acoustic_studies.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/common_simulation_helpers.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/data_analysis.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/deformation_examples.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/dislocation_indentation.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/shifting_examples.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/stress_controlled_examples.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/zanzotto_examples.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/shifted_dislocation_study.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/experiments/stiffness_shear_study.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/shift_vertical_horizontal.cpp"
)

file(GLOB_RECURSE LIB_SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)
list(FILTER LIB_SOURCES EXCLUDE REGEX ".*main\\.cpp$")
list(FILTER LIB_SOURCES EXCLUDE REGEX ".*main_splines\\.cpp$")
list(REMOVE_ITEM LIB_SOURCES ${EXPERIMENT_SOURCES})
add_library(lattice_lib STATIC
    ${LIB_SOURCES}
    ${EXPERIMENT_SOURCES}
)

# Link Eigen to lattice_lib properly
if(TARGET Eigen3::Eigen)
    target_link_libraries(lattice_lib PUBLIC Eigen3::Eigen)
else()
    target_include_directories(lattice_lib PUBLIC ${EIGEN3_INCLUDE_DIR})
endif()

# Add compiler flags and definitions
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(lattice_lib PRIVATE $<$<CONFIG:Release>:-O3;${LATTICE_ARCH_FLAG};-flto;-ffast-math;-fno-finite-math-only>)
    if(MTM_SANITIZER_COMPILE_FLAGS)
        target_compile_options(lattice_lib PRIVATE ${MTM_SANITIZER_COMPILE_FLAGS})
    endif()
endif()

# Add Armadillo preprocessor definition if found
if(ARMADILLO_FOUND)
    target_compile_definitions(lattice_lib PRIVATE USE_ARMADILLO=1)
    message(STATUS "Armadillo support ENABLED - USE_ARMADILLO=1 defined")
else()
    message(STATUS "Armadillo support DISABLED")
endif()

# Add ARPACK preprocessor definition if found
if(ARPACK_FOUND)
    target_compile_definitions(lattice_lib PRIVATE USE_ARPACK=1)
    message(STATUS "ARPACK support ENABLED - USE_ARPACK=1 defined")
else()
    message(STATUS "ARPACK support DISABLED")
endif()

# Add ITensor preprocessor definition if found
if(ITENSOR_FOUND)
    target_compile_definitions(lattice_lib PRIVATE USE_ITENSOR=1)
    message(STATUS "ITensor support ENABLED - USE_ITENSOR=1 defined")
else()
    message(STATUS "ITensor support DISABLED")
endif()

# Add Spectra preprocessor definition if found
if(SPECTRA_FOUND)
    target_compile_definitions(lattice_lib PRIVATE USE_SPECTRA=1)
    message(STATUS "Spectra support ENABLED - USE_SPECTRA=1 defined")
else()
    message(STATUS "Spectra support DISABLED")
endif()

# Add Accelerate preprocessor definition if found
if(ACCELERATE_FOUND)
    target_compile_definitions(lattice_lib PRIVATE USE_ACCELERATE=1)
    message(STATUS "Apple Accelerate support ENABLED - USE_ACCELERATE=1 defined")
else()
    message(STATUS "Apple Accelerate support DISABLED")
endif()

# CHOLMOD (SuiteSparse) supernodal Cholesky for the L-BFGS stiffness preconditioner;
# without it PreconditionedLBFGS falls back to Eigen's SimplicialLLT.
find_path(CHOLMOD_INCLUDE_DIR cholmod.h PATH_SUFFIXES suitesparse)
find_library(CHOLMOD_LIBRARY cholmod)
if(CHOLMOD_INCLUDE_DIR AND CHOLMOD_LIBRARY)
    target_include_directories(lattice_lib PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_compile_definitions(lattice_lib PRIVATE USE_CHOLMOD=1)
    target_link_libraries(lattice_lib PUBLIC ${CHOLMOD_LIBRARY})
    message(STATUS "CHOLMOD support ENABLED - USE_CHOLMOD=1 defined (${CHOLMOD_LIBRARY})")
else()
    message(STATUS "CHOLMOD support DISABLED (Eigen SimplicialLLT preconditioner)")
endif()

# Create main executable
add_executable(lattice_triangulation "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp")

# Link Eigen to main executable properly
if(TARGET Eigen3::Eigen)
    target_link_libraries(lattice_triangulation PUBLIC Eigen3::Eigen)
else()
    target_include_directories(lattice_triangulation PUBLIC ${EIGEN3_INCLUDE_DIR})
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(lattice_triangulation PRIVATE $<$<CONFIG:Release>:-O3;${LATTICE_ARCH_FLAG};-flto;-ffast-math;-fno-finite-math-only>)
    if(MTM_SANITIZER_COMPILE_FLAGS)
        target_compile_options(lattice_triangulation PRIVATE ${MTM_SANITIZER_COMPILE_FLAGS})
        target_link_options(lattice_triangulation PRIVATE ${MTM_SANITIZER_LINK_FLAGS})
    endif()
endif()

# Add Armadillo definition to main executable too
if(ARMADILLO_FOUND)
    target_compile_definitions(lattice_triangulation PRIVATE USE_ARMADILLO=1)
endif()

# Add ARPACK definition to main executable too
if(ARPACK_FOUND)
    target_compile_definitions(lattice_triangulation PRIVATE USE_ARPACK=1)
endif()

# Add ITensor definition to main executable too
if(ITENSOR_FOUND)
    target_compile_definitions(lattice_triangulation PRIVATE USE_ITENSOR=1)
endif()

# Add Spectra definition to main executable too
if(SPECTRA_FOUND)
    target_compile_definitions(lattice_triangulation PRIVATE USE_SPECTRA=1)
endif()

# Add Accelerate definition to main executable too
if(ACCELERATE_FOUND)
    target_compile_definitions(lattice_triangulation PRIVATE USE_ACCELERATE=1)
endif()

# Set up base libraries for linking
set(BASE_LIBRARIES
    lattice_lib
    ${CGAL_LIBRARIES}
    ${Boost_LIBRARIES}
    alglib
)

# Add Armadillo libraries if found
if(ARMADILLO_FOUND)
    list(APPEND BASE_LIBRARIES ${ARMADILLO_LIBRARIES})
endif()

# Add ARPACK libraries if found
if(ARPACK_FOUND)
    list(APPEND BASE_LIBRARIES ${ARPACK_LIBRARIES})
endif()

# Add ITensor libraries if found
if(ITENSOR_FOUND)
    list(APPEND BASE_LIBRARIES ${ITENSOR_LIBRARIES})
endif()

# Add Accelerate framework if found
if(ACCELERATE_FOUND)
    list(APPEND BASE_LIBRARIES ${ACCELERATE_LIBRARY})
endif()

# Note: Spectra is header-only, so no libraries to link

# Link libraries to main executable
target_link_libraries(lattice_triangulation ${BASE_LIBRARIES})

# Add OpenMP if available
if(OpenMP_CXX_FOUND)
    target_link_libraries(lattice_triangulation OpenMP::OpenMP_CXX)
endif()

# L-BFGS preconditioner benchmark (benchmarks/ is outside the src/ glob)
add_executable(benchmark_preconditioner
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/benchmark_preconditioner.cpp")
if(TARGET Eigen3::Eigen)
    target_link_libraries(benchmark_preconditioner PUBLIC Eigen3::Eigen)
else()
    target_include_directories(benchmark_preconditioner PUBLIC ${EIGEN3_INCLUDE_DIR})
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(benchmark_preconditioner PRIVATE $<$<CONFIG:Release>:-O3;${LATTICE_ARCH_FLAG};-flto;-ffast-math;-fno-finite-math-only>)
    if(MTM_SANITIZER_COMPILE_FLAGS)
        target_compile_options(benchmark_preconditioner PRIVATE ${MTM_SANITIZER_COMPILE_FLAGS})
        target_link_options(benchmark_preconditioner PRIVATE ${MTM_SANITIZER_LINK_FLAGS})
    endif()
endif()
get_target_property(MAIN_EXE_DEFINITIONS lattice_triangulation COMPILE_DEFINITIONS)
if(MAIN_EXE_DEFINITIONS)
    target_compile_definitions(benchmark_preconditioner PRIVATE ${MAIN_EXE_DEFINITIONS})
endif()
target_link_libraries(benchmark_preconditioner ${BASE_LIBRARIES})
if(OpenMP_CXX_FOUND)
    target_link_libraries(benchmark_preconditioner OpenMP::OpenMP_CXX)
endif()

# Add test executable if tests directory exists
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests")
    file(GLOB TEST_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp")
    if(TEST_SOURCES)
        add_executable(run_tests ${TEST_SOURCES})
        
        # Link Eigen to tests properly
        if(TARGET Eigen3::Eigen)
            target_link_libraries(run_tests PUBLIC Eigen3::Eigen)
        else()
            target_include_directories(run_tests PUBLIC ${EIGEN3_INCLUDE_DIR})
        endif()
        
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
            target_compile_options(run_tests PRIVATE $<$<CONFIG:Release>:-O3;${LATTICE_ARCH_FLAG};-flto> -UNDEBUG)
            if(MTM_SANITIZER_COMPILE_FLAGS)
                target_compile_options(run_tests PRIVATE ${MTM_SANITIZER_COMPILE_FLAGS})
                target_link_options(run_tests PRIVATE ${MTM_SANITIZER_LINK_FLAGS})
            endif()
        endif()
        
        # Add definitions to tests
        if(ARMADILLO_FOUND)
            target_compile_definitions(run_tests PRIVATE USE_ARMADILLO=1)
        endif()
        if(ARPACK_FOUND)
            target_compile_definitions(run_tests PRIVATE USE_ARPACK=1)
        endif()
        if(ITENSOR_FOUND)
            target_compile_definitions(run_tests PRIVATE USE_ITENSOR=1)
        endif()
        if(SPECTRA_FOUND)
            target_compile_definitions(run_tests PRIVATE USE_SPECTRA=1)
        endif()
        if(ACCELERATE_FOUND)
            target_compile_definitions(run_tests PRIVATE USE_ACCELERATE=1)
        endif()
        
        # Set up test libraries
        set(TEST_LIBRARIES
            lattice_lib
            ${CGAL_LIBRARIES}
            ${Boost_LIBRARIES}
            alglib
        )
        
        if(ARMADILLO_FOUND)
            list(APPEND TEST_LIBRARIES ${ARMADILLO_LIBRARIES})
        endif()
        
        if(ARPACK_FOUND)
            list(APPEND TEST_LIBRARIES ${ARPACK_LIBRARIES})
        endif()
        
        if(ITENSOR_FOUND)
            list(APPEND TEST_LIBRARIES ${ITENSOR_LIBRARIES})
        endif()
        
        if(ACCELERATE_FOUND)
            list(APPEND TEST_LIBRARIES ${ACCELERATE_LIBRARY})
        endif()
        
        target_link_libraries(run_tests ${TEST_LIBRARIES})
        
        if(OpenMP_CXX_FOUND)
            target_link_libraries(run_tests OpenMP::OpenMP_CXX)
        endif()

        enable_testing()
        add_test(NAME run_tests COMMAND run_tests)
    endif()
endif()

# Print build information
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ Compiler: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
message(STATUS "Release flags: ${CMAKE_CXX_FLAGS_RELEASE}")
message(STATUS "Eigen3 include dir: ${EIGEN3_INCLUDE_DIR}")
if(ACCELERATE_FOUND)
    message(STATUS "Accelerate framework: ${ACCELERATE_LIBRARY}")
endif()
if(ARMADILLO_FOUND)
    message(STATUS "Armadillo version: ${ARMADILLO_VERSION_STRING}")
endif()
if(ARPACK_FOUND)
    message(STATUS "ARPACK libraries: ${ARPACK_LIBRARIES}")
endif()
message(STATUS "ITensor directory: ${ITENSOR_DIR}")
message(STATUS "ITensor library: ${ITENSOR_LIBRARY}")
message(STATUS "Spectra directory: ${SPECTRA_DIR}")
if(SPECTRA_FOUND)
    message(STATUS "Spectra include: ${SPECTRA_INCLUDE_DIR}")
endif()
