cmake_minimum_required(VERSION 3.21)
project(BSB2 LANGUAGES CXX)

set(Geant4_DIR "C:/Program Files/Geant4-11.4/lib/cmake/Geant4"
    CACHE PATH "Geant4 CMake config directory")

find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

function(add_sim target source)
    add_executable(${target} "${CMAKE_CURRENT_SOURCE_DIR}/${source}")
    target_link_libraries(${target} PRIVATE ${Geant4_LIBRARIES})
    target_compile_features(${target} PRIVATE cxx_std_17)

    # DLLs next to the exe — no PATH changes needed at runtime
    add_custom_command(TARGET ${target} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:${target}>
            $<TARGET_FILE_DIR:${target}>
        COMMAND_EXPAND_LISTS
    )
endfunction()

add_sim(sim01 "01-feasibility-minimal-em-shower.cc")
add_sim(sim02 "02-neutron-behaviour-first-steplog.cc")
add_sim(sim03 "03-neutron-behaviour-ui-beam-control.cc")
add_sim(sim04 "04-neutron-behaviour-per-event-refactor.cc")
add_sim(sim05 "05-full-3layer-detector-single-beam-check.cc")
add_sim(sim06 "06-sipm-readout-geometry-study.cc")
add_sim(sim07 "07-em-resolution-scan-proof-of-concept.cc")
add_sim(sim08 "08-em-resolution-scan-refined-ftfp.cc")
add_sim(sim09 "09-final-bsb2-all-beams-graded-vs-uniform.cc")
add_sim(simQQ "QQ-sipm-5sublayer-neutron-qgsp (old concept).cc")
