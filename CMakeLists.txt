cmake_minimum_required(VERSION 3.15)

project(SMS VERSION "1.0" LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if (CMAKE_BUILD_TYPE)
  message("Build type set to ${CMAKE_BUILD_TYPE}.")
else()
  set(CMAKE_BUILD_TYPE Release)
endif ()

option(GLASGOW "Enable the Glasgow Subgraph Solver" OFF)
if (GLASGOW)
	add_compile_definitions(GLASGOW)
	include_directories(glasgow-subgraph-solver)
	link_libraries("${PROJECT_SOURCE_DIR}/glasgow-subgraph-solver/build/gss/libglasgow_subgraphs.a")
	link_libraries("pthread")
	if(NOT APPLE)
		link_libraries("stdc++fs")
	endif()
	# The pinned Glasgow release uses Boost. Newer static archives also need GMP.
	load_cache("${PROJECT_SOURCE_DIR}/glasgow-subgraph-solver/build" READ_WITH_PREFIX
		GLASGOW_ GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY)
	if(GLASGOW_GMP_LIBRARY)
		include_directories("${GLASGOW_GMP_INCLUDE_DIR}")
		link_libraries("${GLASGOW_GMPXX_LIBRARY}" "${GLASGOW_GMP_LIBRARY}")
	endif()
	find_package(Boost REQUIRED COMPONENTS container thread iostreams)
	include_directories(${Boost_INCLUDE_DIRS})
	link_libraries(${Boost_LIBRARIES})
	message("-- Linking with the Glasgow Subgraph Solver")
else ()
	message("-- Building without the Glasgow Subgraph Solver")
endif()

add_subdirectory(src)

include(CTest)
if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME cadical_backend
      COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_cadical.py" $<TARGET_FILE:smsg> "${SMS_CADICAL}")
    add_test(NAME dimacs_drat
      COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_drat.py" $<TARGET_FILE:smsg>)
    if(GLASGOW)
      add_test(NAME glasgow_subgraph_counts
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_glasgow.py" $<TARGET_FILE:smsg>)
    endif()
    add_test(NAME graph_interfaces
      COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_interfaces.py" $<TARGET_FILE:smsg>)
    set_tests_properties(graph_interfaces PROPERTIES ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}")
  endif()
endif()
