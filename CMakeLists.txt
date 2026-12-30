cmake_minimum_required(VERSION 3.15)
project(natucpp VERSION 0.1.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(NATUCPP_TOP_LEVEL ON)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
  endif()
else()
  set(NATUCPP_TOP_LEVEL OFF)
endif()
option(NATUCPP_BUILD_EXTRAS "Build the command line, examples and tests" ${NATUCPP_TOP_LEVEL})

# Without fused multiply-add the results match NatuPy to the last digits on every CPU.
if(MSVC)
  set(NATUCPP_FLAGS /utf-8 /fp:precise /D_CRT_SECURE_NO_WARNINGS)
  set(NATUCPP_WARNINGS /W4)
else()
  set(NATUCPP_FLAGS -ffp-contract=off)
  set(NATUCPP_WARNINGS -Wall -Wextra -Wpedantic -Wshadow -Wconversion)
endif()

add_library(natucpp
  src/coefficients.cpp src/coefficients_data.cpp src/drive.cpp src/dynamics.cpp src/model.cpp
  src/readout.cpp src/types.cpp src/vertex_map.cpp)
add_library(natucpp::natucpp ALIAS natucpp)
target_compile_features(natucpp PUBLIC cxx_std_17)
target_include_directories(natucpp PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_options(natucpp PRIVATE ${NATUCPP_FLAGS} ${NATUCPP_WARNINGS})

if(NATUCPP_BUILD_EXTRAS)
  find_package(Threads REQUIRED)
  function(natucpp_program target source)
    add_executable(${target} ${source})
    target_link_libraries(${target} PRIVATE natucpp Threads::Threads)
    target_compile_options(${target} PRIVATE ${NATUCPP_FLAGS} ${NATUCPP_WARNINGS})
  endfunction()

  natucpp_program(natucpp_cli cli/main.cpp)
  set_target_properties(natucpp_cli PROPERTIES OUTPUT_NAME natucpp)
  natucpp_program(bounce examples/bounce.cpp)
  natucpp_program(character examples/character.cpp)
  natucpp_program(crowd examples/crowd.cpp)

  enable_testing()
  natucpp_program(test_library tests/test_library.cpp)
  add_test(NAME library COMMAND test_library ${PROJECT_SOURCE_DIR}/tests/data/golden.json)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_FOUND)
    add_test(NAME command_line
      COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/test_cli.py $<TARGET_FILE:natucpp_cli>)
  endif()
endif()
