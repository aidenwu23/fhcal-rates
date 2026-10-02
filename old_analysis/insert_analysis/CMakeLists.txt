find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)

add_executable(old_insert_occupancy occupancy/occupancy.cc)
target_compile_features(old_insert_occupancy PRIVATE cxx_std_17)
target_include_directories(old_insert_occupancy PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/include
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy
  ${CMAKE_CURRENT_SOURCE_DIR})
target_sources(old_insert_occupancy PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/insert_to_lfhcal.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/contour.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/family.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/with_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/no_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/shared.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/xy.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/channel.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/chip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/mip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/original_insert/src/side.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/family.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/with_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/no_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/shared.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/xy.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/channel.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/chip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/mip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/lfhcal_tiles/src/side.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/family.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/with_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/no_inner_ring.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/shared.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/xy.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/channel.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/chip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/mip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/radius.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/full_lfhcal/src/side.cc)
target_link_libraries(
  old_insert_occupancy
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

add_executable(old_plot_hits plot_hits.cc)
target_compile_features(old_plot_hits PRIVATE cxx_std_17)
target_include_directories(old_plot_hits PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_plot_hits PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_plot_hits
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

add_executable(old_bkg_composition bkg_composition.cc)
target_compile_features(old_bkg_composition PRIVATE cxx_std_17)
target_include_directories(old_bkg_composition PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_bkg_composition PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_bkg_composition
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

add_executable(old_insert_histogram_mip histogram_mip.cc)
target_compile_features(old_insert_histogram_mip PRIVATE cxx_std_17)
target_include_directories(old_insert_histogram_mip PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_insert_histogram_mip PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_insert_histogram_mip
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_insert_occupancy old_plot_hits old_insert_histogram_mip old_bkg_composition RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
