add_executable(insert_plot_hits plot_hits.cc)
add_executable(insert_histogram_mip histogram_mip.cc)
add_executable(insert_bkg_composition bkg_composition.cc ${CMAKE_SOURCE_DIR}/src/classify_hit.cc)

foreach(target insert_plot_hits insert_histogram_mip insert_bkg_composition)
  target_link_libraries(${target} PRIVATE
    rate_io podio::podio EDM4HEP::edm4hep
    ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::RIO)
endforeach()

install(TARGETS insert_plot_hits insert_histogram_mip insert_bkg_composition RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
