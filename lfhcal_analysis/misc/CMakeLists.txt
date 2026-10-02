add_executable(lfhcal_source_scatter
  source_scatter.cc
  ../../scripts/src/utils.cc
  ../../scripts/src/decode_cell_id.cc
  ../../scripts/src/classify_hit.cc)

target_include_directories(lfhcal_source_scatter PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/../../scripts/include)

target_link_libraries(lfhcal_source_scatter PRIVATE
  podio::podio
  podio::podioRootIO
  EDM4HEP::edm4hep
  ROOT::Core
  ROOT::RIO
  ROOT::Hist
  ROOT::Graf
  ROOT::Gpad)
