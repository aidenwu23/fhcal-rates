cmake_minimum_required(VERSION 3.16)
project(lfhcal_analysis LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)

add_executable(lfhcal_rates
  main.cc
  core/rate_outputs.cc
  core/event_channels.cc
  core/shared.cc
  rates/channel.cc
  rates/chip.cc
  plots/contour.cc
  plots/threshold.cc
  plots/radius.cc
  plots/central.cc
  plots/spatial.cc
  reports/source_rate_summary.cc
  ../scripts/src/utils.cc
  ../scripts/src/decode_cell_id.cc
  ../scripts/src/classify_hit.cc)

target_include_directories(lfhcal_rates PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/../scripts/include)

target_link_libraries(lfhcal_rates PRIVATE
  podio::podio
  podio::podioRootIO
  EDM4HEP::edm4hep
  ROOT::Core
  ROOT::RIO
  ROOT::Hist
  ROOT::Graf
  ROOT::Gpad)

add_subdirectory(misc)
