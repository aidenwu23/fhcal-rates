/*

./build/filter \
  -i data/raw/epic/FULL/26.04.1/epic_craterlake/Bkg_Exact1S_2us/GoldCt/10um/DIS/NC/10x275/minQ2=1/pythia8NCDIS_10x275_minQ2=1_beamEffects_xAngle=-0.025_hiDiv_1.0000.edm4hep.root \
  -o data/filtered/lfhcal_0000.root

*/

#include <podio/Frame.h>
#include <podio/ROOTReader.h>
#include <podio/ROOTWriter.h>

#include "../../src/Arguments.h"

#include <iostream>
#include <string>
#include <vector>

int main(int argc, char* argv[]) {
  const auto args = rates::parseArguments(argc, argv);
  podio::ROOTReader reader;
  reader.openFile(args.input.string());
  podio::ROOTWriter writer(args.output.string());

  const auto entries = reader.getEntries("events");

  // Loop over simulation events.
  for (std::size_t i = 0; i < entries; ++i) {
    podio::Frame frame(reader.readEntry("events", i));
    std::vector<std::string> kept;

    // Loop over collections and keep event headers, MC particles and both calorimeters.
    for (const auto& name : frame.getAvailableCollections()) {
      if (name == "EventHeader" || name == "MCParticles" ||
          name.find("LFHCAL") != std::string::npos || name.find("HcalEndcapPInsert") != std::string::npos) {
        kept.push_back(name);
      }
    }

    // Write the selected collections for this event.
    writer.writeFrame(frame, "events", kept);
  }

  writer.finish();
  std::cout << "wrote " << entries << " events to " << args.output << '\n';
}
