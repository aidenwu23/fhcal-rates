#pragma once

#include "core/shared.h"

#include <edm4hep/SimCalorimeterHitCollection.h>

namespace rates::lfhcal_analysis {

EventChannels build_event_channels(const edm4hep::SimCalorimeterHitCollection& hits,
                                   const rates::LFHCALCellIDDecoder& decoder);

}  // namespace rates::lfhcal_analysis
