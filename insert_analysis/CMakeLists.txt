find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Tree)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)

add_executable(insert_occupancy occupancy/occupancy.cc occupancy/outputs.cc)
add_executable(insert_plot_hits plot_hits.cc)
add_executable(insert_histogram_mip histogram_mip.cc)
add_executable(insert_bkg_composition bkg_composition.cc ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc)

foreach(target insert_occupancy insert_plot_hits insert_histogram_mip insert_bkg_composition)
  target_compile_features(${target} PRIVATE cxx_std_17)
  target_include_directories(${target} PRIVATE
    ${CMAKE_SOURCE_DIR}/scripts/include
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/occupancy)
  target_sources(${target} PRIVATE
    ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
    ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
  target_link_libraries(${target} PRIVATE
    podio::podio podio::podioRootIO EDM4HEP::edm4hep
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Tree)
endforeach()

install(TARGETS insert_occupancy insert_plot_hits insert_histogram_mip insert_bkg_composition RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
