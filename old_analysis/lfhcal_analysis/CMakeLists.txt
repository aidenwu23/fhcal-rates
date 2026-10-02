find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)

add_executable(old_lfhcal_occupancy occupancy/occupancy.cc)
target_compile_features(old_lfhcal_occupancy PRIVATE cxx_std_17)
target_include_directories(old_lfhcal_occupancy PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/include
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy
  ${CMAKE_CURRENT_SOURCE_DIR})
target_sources(old_lfhcal_occupancy PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/contour.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/shared.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/family.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/xy.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/channel.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/central.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/chip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/mip.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/multiplicity.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/occupancy/src/radius.cc)
target_link_libraries(
  old_lfhcal_occupancy
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_lfhcal_occupancy RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_executable(old_lfhcal_rate_summary rate_summary.cc)
target_compile_features(old_lfhcal_rate_summary PRIVATE cxx_std_17)
target_include_directories(old_lfhcal_rate_summary PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_lfhcal_rate_summary PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_lfhcal_rate_summary
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO)

add_executable(old_lfhcal_energy_spectrum energy_spectrum.cc)
target_compile_features(old_lfhcal_energy_spectrum PRIVATE cxx_std_17)
target_include_directories(old_lfhcal_energy_spectrum PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_lfhcal_energy_spectrum PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_lfhcal_energy_spectrum
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_lfhcal_rate_summary old_lfhcal_energy_spectrum RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_executable(old_channel_count channel_count.cc)
target_compile_features(old_channel_count PRIVATE cxx_std_17)
target_include_directories(old_channel_count PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_channel_count PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc)
target_link_libraries(
  old_channel_count
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO)

install(TARGETS old_channel_count RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_subdirectory(hit-origins)
add_subdirectory(muons)
