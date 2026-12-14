find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad)
find_package(podio REQUIRED)
find_package(EDM4HEP REQUIRED)

add_executable(old_hit_origins origins.cc)
target_compile_features(old_hit_origins PRIVATE cxx_std_17)
target_include_directories(old_hit_origins PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_sources(old_hit_origins PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/decode_cell_id.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/src/eta.cc
  ${CMAKE_CURRENT_SOURCE_DIR}/src/edep.cc)
target_link_libraries(
  old_hit_origins
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_hit_origins RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_executable(old_MC_eta_and_energy MC_eta_and_energy.cc)
target_compile_features(old_MC_eta_and_energy PRIVATE cxx_std_17)
target_include_directories(old_MC_eta_and_energy PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_MC_eta_and_energy PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc)
target_link_libraries(
  old_MC_eta_and_energy
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_MC_eta_and_energy RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_executable(old_multiplicity multiplicity.cc)
target_compile_features(old_multiplicity PRIVATE cxx_std_17)
target_include_directories(old_multiplicity PRIVATE ${CMAKE_SOURCE_DIR}/scripts/include)
target_sources(old_multiplicity PRIVATE
  ${CMAKE_SOURCE_DIR}/scripts/src/utils.cc
  ${CMAKE_SOURCE_DIR}/scripts/src/classify_hit.cc)
target_link_libraries(
  old_multiplicity
  PRIVATE
    podio::podio
    podio::podioRootIO
    EDM4HEP::edm4hep
    ROOT::Core
    ROOT::RIO
    ROOT::Hist
    ROOT::Graf
    ROOT::Gpad)

install(TARGETS old_multiplicity RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
