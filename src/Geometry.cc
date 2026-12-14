#include "Geometry.h"

#include <DD4hep/Detector.h>
#include <DD4hep/VolumeManager.h>
#include <Evaluator/DD4hepUnits.h>

#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>

namespace rates {
namespace {

dd4hep::Detector& loadDetector() {
  const char* path = std::getenv("DETECTOR_PATH");
  const char* config = std::getenv("DETECTOR_CONFIG");
  if (!path || !config) throw std::runtime_error("Set DETECTOR_PATH and DETECTOR_CONFIG");

  // Load the selected detector geometry and its volume identifiers.
  auto& detector = dd4hep::Detector::getInstance();
  const auto xml = std::filesystem::path(path) / (std::string(config) + ".xml");
  detector.fromCompact(xml.string());
  detector.volumeManager();
  detector.apply("DD4hepVolumeManager", 0, nullptr);
  return detector;
}

}  // namespace

Geometry::Geometry() : converter(loadDetector()) {}

Position Geometry::position(CellID cell) const {

  // Find the cell center in world coordinates.
  const auto point = converter.position(cell);

  if (point.z() == 0) {
    throw std::runtime_error("No forward detector position for cell " + std::to_string(cell) +
                             ". Check DETECTOR_CONFIG against the input geometry.");
  }

  return {point.x() / dd4hep::mm, point.y() / dd4hep::mm};
}

Position Geometry::chipCenter(CellID chip) const {

  // Find the midpoint of opposite towers in the chip block.
  const auto first = position(chip);
  const auto last = position(chip | lfhcal::oppositeTowerMask);
  return {(first.x_mm + last.x_mm) / 2, (first.y_mm + last.y_mm) / 2};
}

}  // namespace rates
