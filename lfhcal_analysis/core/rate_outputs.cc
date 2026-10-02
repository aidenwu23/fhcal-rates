#include "core/rate_outputs.h"

namespace rates::lfhcal_analysis {

void initialize_outputs(RateOutputs& outputs) {
  // Prepare the event-level channel and chip histograms.
  channel::initialize_channel_rates(outputs.fired_channels_per_event);
  chip::initialize_chip_rates(outputs.chip_rates);
}

void fill_outputs(RateOutputs& outputs,
                      const EventChannels& event_channels) {
  EventChannels passing_channels;
  passing_channels.reserve(event_channels.size());
  // Loop over channels and apply the layer-dependent MIP threshold.
  for (const auto& channel : event_channels) {
    const int layer = channel.channel.rlayerz;
    if (channel.energy_gev > kNominalThresholdMIP * channel_mip_energy_gev(layer)) {
      passing_channels.push_back(channel);
    }
  }

  // Update each plot family from the same prepared event.
  channel::fill_channel_rates(outputs.channel_rates_by_layer, outputs.fired_channels_per_event, passing_channels);
  spatial::fill_spatial_rates(outputs.spatial_rates, passing_channels);
  chip::fill_chip_rates(outputs.chip_rates, passing_channels);
  threshold::fill_threshold_rates(outputs.threshold_rates, event_channels);
  radius::fill_radial_chip_rates(outputs.radial_chip_rates, event_channels);
  central::fill_central_channel_rates(outputs.central_channel_rates, event_channels);
  source_rate_summary::fill_source_rate_summary(outputs.source_channel_rates, passing_channels);
}

void write_outputs(TFile& output,
                    const RateOutputs& outputs,
                    const rates::LFHCALCellIDDecoder& decoder,
                    std::uint64_t event_count) {
  // Write each plot family into its own ROOT directory.
  auto* rate_directory = output.mkdir("occupancy");
  channel::write_channel_rates(rate_directory, outputs.channel_rates_by_layer, outputs.fired_channels_per_event, event_count);
  spatial::write_spatial_rates(rate_directory, outputs.spatial_rates, event_count);
  chip::write_chip_rates(rate_directory, outputs.chip_rates, event_count);
  threshold::write_threshold_rates(rate_directory, outputs.threshold_rates, event_count);
  radius::write_radial_chip_rates(rate_directory, outputs.radial_chip_rates, decoder, event_count);
  central::write_central_channel_rates(rate_directory, outputs.central_channel_rates, event_count);
}

}  // namespace rates::lfhcal_analysis
