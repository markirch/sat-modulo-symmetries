set(Boost_USE_STATIC_LIBS OFF)

# set(Boost_USE_MULTITHREADED ON)
# set(Boost_USE_STATIC_RUNTIME OFF)
find_package(Boost 1.74.0 REQUIRED COMPONENTS program_options)
include_directories(${Boost_INCLUDE_DIRS})
link_libraries(${Boost_LIBRARIES})

set(sources "minimalityCheckCommon.cpp" "sms.cpp" "graph.cpp" "useful.cpp" "options.cpp" "minimalityCheck.cpp" "minimalityCheckColex.cpp" "minimalityCheck_dir.cpp" "cubing.cpp" "qbf/universal.cpp" "qbf/universal2.cpp" "qbf/qcirParser.cpp")
list(APPEND sources subgraph_isomorphism_cpp/input.cc subgraph_isomorphism_cpp/preprocess.cc subgraph_isomorphism_cpp/small_subgraph_solver.cc subgraph_isomorphism_cpp/solver.cc subgraph_isomorphism_cpp/subgraph_iso_cpp.cpp)
if(GLASGOW)
	list(APPEND sources "other/forbiddenSubgraph.cpp")
endif()

# append graph propagators
file(GLOB prop_resources "graphPropagators/*.cpp")
message("Graph propagators: ${prop_resources}")

list(APPEND sources ${prop_resources})


set(SMS_CADICAL "upstream" CACHE STRING "CaDiCaL backend (upstream or sms)")
set_property(CACHE SMS_CADICAL PROPERTY STRINGS upstream sms)
if(SMS_CADICAL STREQUAL "upstream")
    set(SMS_CADICAL_EXTENSIONS OFF)
    set(cadical_dir "${PROJECT_SOURCE_DIR}/cadical")
    list(APPEND sources cadical_extensions/unavailable.cpp)
elseif(SMS_CADICAL STREQUAL "sms")
    set(cadical_dir "${PROJECT_SOURCE_DIR}/cadical_sms")
    set(SMS_CADICAL_EXTENSIONS ON)
    list(APPEND sources cadical_extensions/lookahead.cpp cadical_extensions/export.cpp)
else()
    message(FATAL_ERROR "Unknown SMS_CADICAL backend: ${SMS_CADICAL}")
endif()
set(cadical_build build)
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(cadical_build build-debug)
endif()
set(cadical_library "${cadical_dir}/${cadical_build}/libcadical.a")
if(NOT EXISTS "${cadical_library}" OR NOT EXISTS "${cadical_dir}/src/cadical.hpp")
    message(FATAL_ERROR "Missing ${SMS_CADICAL} CaDiCaL. Run ./build-and-install.sh --cadical=${SMS_CADICAL} with the matching build type.")
endif()
message(STATUS "SMS CaDiCaL backend: ${SMS_CADICAL} (${cadical_library})")
configure_file(sms_cadical_config.hpp.in sms_cadical_config.hpp)
include_directories("${CMAKE_CURRENT_BINARY_DIR}")
add_library(cadical STATIC IMPORTED)
set_target_properties(cadical PROPERTIES
    IMPORTED_LOCATION "${cadical_library}"
    INTERFACE_INCLUDE_DIRECTORIES "${cadical_dir}/src")
link_libraries(cadical)

# cross-platform way to elevate the warning level
# -O3 not needed, because it is implied by CMAKE_BUILD_TYPE=Release (which is the default)
if (MSVC)
    # warning level 4
    add_compile_options(/W4)
else()
    # additional warnings
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()


add_library(sms_objects OBJECT ${sources})
set_target_properties(sms_objects PROPERTIES POSITION_INDEPENDENT_CODE ON)
add_library(sms SHARED $<TARGET_OBJECTS:sms_objects>)
add_library(sms_static STATIC $<TARGET_OBJECTS:sms_objects>)

set_target_properties(sms_static PROPERTIES OUTPUT_NAME sms)

# targets must be added *after* all calls to link_libraries()
add_executable(smsg "main.cpp")
target_link_libraries(smsg PRIVATE sms_static)

install(TARGETS
	smsg
	sms
	sms_static
)
install(FILES "${cadical_library}" DESTINATION lib RENAME libsmscadical.a)
install(FILES "sms.hpp" "graph.hpp" "${cadical_dir}/src/cadical.hpp" "${CMAKE_CURRENT_BINARY_DIR}/sms_cadical_config.hpp" "useful.h" "graphChecker.hpp" "minimalityCheck.hpp" DESTINATION include/sms)

install(FILES "${PROJECT_SOURCE_DIR}/completions/smsg.bash"
    DESTINATION share/bash-completion/completions
    RENAME smsg)
