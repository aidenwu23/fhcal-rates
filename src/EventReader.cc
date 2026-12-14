#include "EventReader.h"
#include "utils.h"

#include <edm4eic/RawCALOROCHitCollection.h>
#include <edm4hep/SimCalorimeterHitCollection.h>
#include <podio/Frame.h>
#include <podio/ROOTReader.h>

#include <iostream>
#include <stdexcept>

namespace rates {

namespace {

void readEvents(const std::filesystem::path& input,
                const std::function<void(const podio::Frame&)>& process) {
  const auto files = rates::inputFiles(input);
  FileProgress progress(files.size(), std::cerr);
  std::size_t events = 0;

  // Loop over input ROOT files.
  for (const auto& path : files) {
    progress.tick();
    podio::ROOTReader reader;
    reader.openFile(path.string());
    const auto entries = reader.getEntries("events");

    // Loop over events in this file.
    for (std::size_t i = 0; i < entries; ++i) {
      process(podio::Frame(reader.readEntry("events", i)));
    }
    events += entries;
  }

  std::cerr << '\n';
  if (!events) throw std::runtime_error("No events in " + input.string());
}

}  // namespace

LFHCal readLFHCal(const std::filesystem::path& input) {

  // Accumulate channel and chip counts from LFHCal CALOROC hits.
  LFHCal detector;
  readEvents(input, [&](const podio::Frame& event) {
    detector.process(event.get<edm4eic::RawCALOROCHitCollection>("LFHCALCALOROCHits"));
  });
  return detector;
}

Insert readInsert(const std::filesystem::path& input) {

  // Accumulate tile counts from insert CALOROC hits.
  Insert detector;
  readEvents(input, [&](const podio::Frame& event) {
    detector.process(event.get<edm4eic::RawCALOROCHitCollection>("HcalEndcapPInsertCALOROCHits"));
  });
  return detector;
}

void forEachInsertHit(const std::filesystem::path& input,
                      const std::function<void(const edm4hep::SimCalorimeterHit&)>& process) {
  readEvents(input, [&](const podio::Frame& event) {

    // Loop over simulated insert hits for the energy and position diagnostics.
    for (const auto& hit : event.get<edm4hep::SimCalorimeterHitCollection>("HcalEndcapPInsertHits")) {
      process(hit);
    }
  });
}

}  // namespace rates
