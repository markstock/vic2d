#
# vic2d CMake config file
#
CMAKE_MINIMUM_REQUIRED ( VERSION 3.5...3.31 )
PROJECT ( vic2d )
ENABLE_LANGUAGE (Fortran)

SET_PROPERTY(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo")
IF (NOT CMAKE_BUILD_TYPE)
  SET (CMAKE_BUILD_TYPE "Release")
ENDIF ()
SET (CMAKE_BUILD_TYPE "Release" CACHE STRING "Select which configuration to build")
SET (CMAKE_INSTALL_PREFIX CACHE PATH "Installation location for binaries, sample inputs, and licenses")
SET (USE_OMP FALSE CACHE BOOL "Use OpenMP multithreading")
SET (CMAKE_VERBOSE_MAKEFILE on)
SET (CMAKE_EXPORT_COMPILE_COMMANDS on)

IF( NOT CMAKE_BUILD_TYPE )
  SET( CMAKE_BUILD_TYPE "Release" )
ENDIF()

IF (CMAKE_C_COMPILER_ID STREQUAL "GNU")
  SET (CMAKE_C_FLAGS "-Wall -Wformat -std=c99")
  SET (CMAKE_C_FLAGS_DEBUG "-O0 -funroll-loops -ffast-math -g -ggdb -fbounds-check")
  SET (CMAKE_C_FLAGS_RELEASE "-O2 -funroll-loops -ffast-math -fomit-frame-pointer")
  SET (CMAKE_C_FLAGS_RELWITHDEBINFO "-O2 -funroll-loops -ffast-math -fomit-frame-pointer -g -ggdb3")
ELSEIF (CMAKE_C_COMPILER_ID MATCHES "Clang")
  # matches both LLVM "Clang" and Apple's "AppleClang"
  SET (CMAKE_C_FLAGS "-Wall -Wformat -std=c99")
  SET (CMAKE_C_FLAGS_DEBUG "-O0 -g -ggdb")
  SET (CMAKE_C_FLAGS_RELEASE "-O3")
  SET (CMAKE_C_FLAGS_RELWITHDEBINFO "-O3 -g -ggdb")
ELSEIF (MSVC)
  SET (CMAKE_C_FLAGS "/Ox")
ENDIF ()

# Fortran flags depend on the Fortran compiler, not on the C compiler
# (on macOS the usual pair is AppleClang + Homebrew gfortran)
IF (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  SET (CMAKE_Fortran_FLAGS "-Wall -ffixed-line-length-none -Wextra -fno-frontend-optimize")
  SET (CMAKE_Fortran_FLAGS_DEBUG "-O0 -funroll-loops -ffast-math -g -ggdb -fbounds-check")
  SET (CMAKE_Fortran_FLAGS_RELEASE "-O2 -funroll-loops -ffast-math -fomit-frame-pointer")
  SET (CMAKE_Fortran_FLAGS_RELWITHDEBINFO "-O2 -funroll-loops -ffast-math -fomit-frame-pointer -g -ggdb3")
  IF(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
    SET (CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-argument-mismatch")
  ENDIF ()
ENDIF ()

# suppress the FindOpenMP warnings
cmake_policy(SET CMP0054 NEW)

# allow -flto with static libraries
# https://stackoverflow.com/questions/39236917/using-gccs-link-time-optimization-with-static-linked-libraries
#SET(CMAKE_AR  "gcc-ar")
#SET(CMAKE_C_ARCHIVE_CREATE "<CMAKE_AR> qcs <TARGET> <LINK_FLAGS> <OBJECTS>")
#SET(CMAKE_C_ARCHIVE_FINISH   true)

IF ( WIN32 )

  SET ( PLATFORM_LIBS ${FRAMEWORK_LIBS} )

  # OpenMP for multithreading
  IF( USE_OMP )
    FIND_PACKAGE (OpenMP REQUIRED)
    IF (OPENMP_FOUND)
      #MESSAGE ("OPENMP FOUND")
      SET (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
      SET (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
      SET (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    ENDIF ()
  ENDIF()

  SET( EXTERNAL_LIBS png z )

ELSEIF ( APPLE )

  INCLUDE_DIRECTORIES ( /System/Library/Frameworks )
  FIND_LIBRARY (COCOA_LIBRARY Cocoa)
  FIND_LIBRARY (IOKIT_LIBRARY IOKit)
  MARK_AS_ADVANCED (COCOA_LIBRARY IOKIT_LIBRARY)

  SET (PLATFORM_LIBS ${FRAMEWORK_LIBS} ${COCOA_LIBRARY} ${IOKIT_LIBRARY})

  # OpenMP for multithreading
  # Apple's clang has no bundled OpenMP runtime: use Homebrew's libomp
  # (brew install libomp), or pass -DOpenMP_ROOT=/path/to/libomp
  IF( USE_OMP )
    IF (NOT OpenMP_ROOT AND EXISTS "/opt/homebrew/opt/libomp")
      SET (OpenMP_ROOT "/opt/homebrew/opt/libomp")
    ELSEIF (NOT OpenMP_ROOT AND EXISTS "/usr/local/opt/libomp")
      SET (OpenMP_ROOT "/usr/local/opt/libomp")
    ENDIF ()
    FIND_PACKAGE (OpenMP REQUIRED COMPONENTS C)
    SET (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    INCLUDE_DIRECTORIES (${OpenMP_C_INCLUDE_DIRS})
    SET (OMP_LIBS OpenMP::OpenMP_C)
  ELSE ()
    SET (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wno-unknown-pragmas")
  ENDIF()

  # libpng (and zlib) from Homebrew or elsewhere: brew install libpng
  FIND_PACKAGE (PNG REQUIRED)
  SET( EXTERNAL_LIBS PNG::PNG ${OMP_LIBS} )

ELSEIF ( UNIX )

  # OpenMP for multithreading
  IF( USE_OMP )
    FIND_PACKAGE( OpenMP REQUIRED )
    IF( OPENMP_FOUND )
      #message("OPENMP FOUND")
      SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
      SET(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
      SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${OpenMP_C_FLAGS}")
    ENDIF()
  ELSE()
    # suppress the warning
    SET (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wno-unknown-pragmas")
    # need to find pthreads (for std::async?)
    FIND_PACKAGE( Threads REQUIRED )
  ENDIF()

  SET( EXTERNAL_LIBS png z )

ENDIF ()

INCLUDE_DIRECTORIES ( "src" )
ADD_DEFINITIONS (${CPREPROCDEFS})

SET(HEADERS2D "src/vicmoc.h"
			"src/libvicmoc2d.h"
			"src/particles.h"
			"src/inout.h"
			"src/utility.h" )
SET(LIBSRCS2D ${HEADERS2D}
            "src/libvicmoc2d.c"
            "src/gr2.f"
            "src/utility.c"
            "src/maskops.c"
            "src/mud2sp_extern.c"
            "src/mud2sp_full.f" )
SET(SRCS2D ${HEADERS2D}
            "src/vic2d.c"
            "src/particles.c"
            "src/inout.c" )

SET(HEADERS3D "src/vicmoc.h"
			"src/libvicmoc3d.h"
			"src/inout.h"
			"src/utility.h" )
SET(LIBSRCS3D ${HEADERS3D}
            "src/libvicmoc3d.c"
            "src/gr3.f"
            "src/utility.c"
            "src/mud3sp.f" )
SET(SRCS3D ${HEADERS3D}
            "src/vic3d.c"
            "src/inout.c" )

# targets
ADD_LIBRARY ( "vicmoc2d" STATIC ${LIBSRCS2D} )
ADD_EXECUTABLE ( "vic2d" ${SRCS2D} )
TARGET_LINK_LIBRARIES( "vic2d" "vicmoc2d" ${EXTERNAL_LIBS} )

ADD_LIBRARY ( "vicmoc3d" STATIC ${LIBSRCS3D} )
ADD_EXECUTABLE ( "vic3d" ${SRCS3D} )
TARGET_LINK_LIBRARIES( "vic3d" "vicmoc3d" ${EXTERNAL_LIBS} )
