#pragma once

#include "Arguments.h"
#include "RateAnalysis.h"

#include <filesystem>
#include <functional>

namespace edm4hep { class SimCalorimeterHit; }

namespace rates {

LFHCal readLFHCal(const std::filesystem::path& input);
Insert readInsert(const std::filesystem::path& input);
void forEachInsertHit(const std::filesystem::path& input,
                      const std::function<void(const edm4hep::SimCalorimeterHit&)>& process);

}  // namespace rates
