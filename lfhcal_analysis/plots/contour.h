#pragma once

#include <TDirectory.h>

#include <vector>

namespace rates::lfhcal_analysis::contour {

void write_chip_rate_contours(TDirectory* parent,
                  const std::vector<double>& chip_rates_hz,
                  const std::vector<double>& mean_fired_channels);

}  // namespace rates::lfhcal_analysis::contour
