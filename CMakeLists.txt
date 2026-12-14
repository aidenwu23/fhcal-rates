cmake_minimum_required(VERSION 3.16)
project(background-rates LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

include(GNUInstallDirs)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Tree)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)
find_package(EDM4EIC REQUIRED)
find_package(DD4hep REQUIRED COMPONENTS DDCore DDRec)

add_library(rate_analysis STATIC src/RateAnalysis.cc src/Geometry.cc)
target_link_libraries(rate_analysis PUBLIC DD4hep::DDCore DD4hep::DDRec PRIVATE EDM4EIC::edm4eic)
target_include_directories(rate_analysis PUBLIC src)

add_library(rate_io STATIC
  src/EventReader.cc
  src/Plotting.cc
  src/utils.cc
  lfhcal/Plots.cc
  lfhcal/Spatial.cc
  insert/Plots.cc)
target_link_libraries(rate_io PUBLIC rate_analysis PRIVATE
  EDM4EIC::edm4eic EDM4HEP::edm4hep podio::podio podio::podioRootIO
  ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Tree)

add_executable(lfhcal_main lfhcal/main.cc)
add_executable(insert_main insert/main.cc)
target_link_libraries(lfhcal_main PRIVATE rate_io)
target_link_libraries(insert_main PRIVATE rate_io)
install(TARGETS lfhcal_main insert_main RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_subdirectory(scripts/data_prep)
add_subdirectory(insert)
add_subdirectory(lfhcal/misc)

add_subdirectory(archive/insert_analysis)
add_subdirectory(archive/lfhcal_analysis)
