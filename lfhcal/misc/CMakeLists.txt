add_executable(lfhcal_source_scatter
  source_scatter.cc
  ../../src/utils.cc
  ../../src/classify_hit.cc)

target_include_directories(lfhcal_source_scatter PRIVATE ${CMAKE_SOURCE_DIR}/src)

target_link_libraries(lfhcal_source_scatter PRIVATE
  podio::podio
  podio::podioRootIO
  EDM4HEP::edm4hep
  ROOT::Core
  ROOT::RIO
  ROOT::Hist
  ROOT::Graf
  ROOT::Gpad)
