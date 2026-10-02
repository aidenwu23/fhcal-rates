#include "rates/channel.h"

#include <TH1D.h>

#include <string>

namespace rates::lfhcal_analysis::channel {

void initialize_channel_rates(std::array<TH1D*, kNChannelTypes>& fired_channels_per_event) {
  // Create one event-wise fired-channel histogram for each channel type.
  for (int type = 0; type < kNChannelTypes; ++type) {
    fired_channels_per_event[type] = new TH1D(
        ("h_" + channel_type_name(type) + "_channels_event").c_str(),
        (channel_type_title(type) + ";fired channels/event;events").c_str(),
        200,
        0.0,
        2000.0);
  }
}

void fill_channel_rates(std::array<LayerChannelRates, kNReadoutLayers + 1>& channel_rates_by_layer,
                        std::array<TH1D*, kNChannelTypes>& fired_channels_per_event,
                        const EventChannels& passing_channels) {
  std::array<int, kNChannelTypes> fired_channels_by_type{};

  // Loop over passing channels and count each channel once per event.
  for (const auto& event_channel : passing_channels) {
    const int layer = event_channel.channel.rlayerz;
    for (int group : {layer, kAllLayers}) {
      auto& stats = channel_rates_by_layer[group].channels[event_channel.channel];
      stats.x_mm = event_channel.x_mm;
      stats.y_mm = event_channel.y_mm;
      ++stats.passing_events;
    }
    ++fired_channels_by_type[channel_type(layer)];
  }

  // Loop over channel types and record their event-level multiplicity.
  for (int type = 0; type < kNChannelTypes; ++type) {
    fired_channels_per_event[type]->Fill(fired_channels_by_type[type]);
  }
}

void write_channel_rates(TDirectory* parent,
                  const std::array<LayerChannelRates, kNReadoutLayers + 1>& channel_rates_by_layer,
                  const std::array<TH1D*, kNChannelTypes>& fired_channels_per_event,
                  std::uint64_t n_events) {
  // Create the channel hit-rate and data-rate output groups.
  auto* hit_dir = parent->mkdir("channel_hit_rate");
  auto* data_dir = parent->mkdir("channel_data_rate");
  auto* hit_hist_dir = hit_dir->mkdir("hists");
  auto* data_hist_dir = data_dir->mkdir("hists");
  const double total_time_sec = static_cast<double>(n_events) * kEventWindowSec;

  // Build pooled rate distributions for 5-tile and 10-tile channels.
  for (int type = 0; type < kNChannelTypes; ++type) {
    const std::string name = channel_type_name(type);
    const int first_layer = type == 0 ? 0 : kNFiveTileLayers;
    const int last_layer = type == 0 ? kNFiveTileLayers - 1 : kNReadoutLayers - 1;

    hit_hist_dir->cd();
    TH1D hit_rate(("h_" + name + "_hit_rate").c_str(),
                  (channel_type_title(type) + ";rate [Hz/channel];channels").c_str(),
                  240,
                  0.0,
                  2.0e5);
    data_hist_dir->cd();
    TH1D data_rate(("h_" + name + "_data_rate").c_str(),
                   (channel_type_title(type) + ";data rate [Mb/s/channel];channels").c_str(),
                   240,
                   0.0,
                   30.0);

    // Pool channels from every layer with the same longitudinal tile count.
    for (int layer = first_layer; layer <= last_layer; ++layer) {
      for (const auto& [channel_id, stats] : channel_rates_by_layer[layer].channels) {
        (void)channel_id;
        hit_rate.Fill(static_cast<double>(stats.passing_events) / total_time_sec);
        data_rate.Fill(static_cast<double>(stats.passing_events) * kBitsPerHit * kSamplesPerEvent /
                       (total_time_sec * 1.0e6));
      }
    }

    // Write this channel type's histograms and canvases.
    hit_hist_dir->cd();
    hit_rate.Write();
    fired_channels_per_event[type]->Write();
    draw_and_write(hit_dir,
                   &hit_rate,
                   ("c_" + name + "_hit_rate").c_str(),
                   false,
                   true);
    draw_and_write(hit_dir,
                   fired_channels_per_event[type],
                   ("c_" + name + "_channels_event").c_str(),
                   false,
                   true);
    data_hist_dir->cd();
    data_rate.Write();
    draw_and_write(data_dir,
                   &data_rate,
                   ("c_" + name + "_data_rate").c_str(),
                   false,
                   true);
  }

}

}  // namespace rates::lfhcal_analysis::channel
