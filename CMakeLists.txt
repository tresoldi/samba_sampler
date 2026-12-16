cmake_minimum_required(VERSION 3.20)

project(samba
    VERSION 1.0.0
    DESCRIPTION "SAMBA: language samples, drawn and evaluated"
    LANGUAGES C
)

option(SAMBA_BUILD_TESTS "Build the C tests" ON)
option(SAMBA_WERROR "Treat compiler warnings as errors (intended for CI)" OFF)
set(SAMBA_ENABLE_SANITIZER "" CACHE STRING "Enable sanitizer: address or undefined")

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# The sources are listed so that a new module is a deliberate change.
set(SAMBA_SOURCES
    src/api.c
    src/core.c
    src/dataset.c
    src/dmath.c
    src/evaluate.c
    src/matrix.c
    src/params.c
    src/request.c
    src/rng.c
    src/strategy.c
    src/tree.c
)

set(SAMBA_WARNINGS -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wstrict-prototypes -Wmissing-prototypes)
# No contraction of a * b + c into a fused multiply-add: results must be the
# same bits on every platform (docs/method/determinism.md).
set(SAMBA_FP -ffp-contract=off)

add_library(samba_objects OBJECT ${SAMBA_SOURCES})
target_include_directories(samba_objects PUBLIC include PRIVATE src)
target_compile_options(samba_objects PRIVATE ${SAMBA_WARNINGS} ${SAMBA_FP})
set_target_properties(samba_objects PROPERTIES POSITION_INDEPENDENT_CODE ON C_VISIBILITY_PRESET hidden)
if(SAMBA_WERROR)
    target_compile_options(samba_objects PRIVATE -Werror)
endif()
if(SAMBA_ENABLE_SANITIZER)
    target_compile_options(samba_objects PUBLIC -fsanitize=${SAMBA_ENABLE_SANITIZER} -fno-omit-frame-pointer)
    target_link_options(samba_objects PUBLIC -fsanitize=${SAMBA_ENABLE_SANITIZER})
endif()

add_library(samba STATIC $<TARGET_OBJECTS:samba_objects>)
target_include_directories(samba PUBLIC include)
find_library(MATH_LIBRARY m)
if(MATH_LIBRARY)
    target_link_libraries(samba PUBLIC ${MATH_LIBRARY})
endif()
if(SAMBA_ENABLE_SANITIZER)
    target_link_options(samba PUBLIC -fsanitize=${SAMBA_ENABLE_SANITIZER})
endif()

if(SAMBA_BUILD_TESTS)
    enable_testing()
    foreach(t core rng dmath dataset tree strategies strata evaluate)
        add_executable(test_${t} tests/c/test_${t}.c)
        target_include_directories(test_${t} PRIVATE src tests/c)
        target_link_libraries(test_${t} PRIVATE samba)
        target_compile_options(test_${t} PRIVATE ${SAMBA_FP})
        add_test(NAME ${t} COMMAND test_${t})
    endforeach()
endif()
