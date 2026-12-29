/**
 * @file SignalModelData.hpp
 * @brief Concept for model data that declares signal inlets and outlets.
 */

#pragma once

#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Signals
  {
    /// Concept implemented by model data containers that connect to signal connectors.
    ///
    /// Any model family (PhasorDynamics, etc.) whose data provides signal
    /// inlet and outlet enums and the corresponding signal connector IDs can use
    /// `SignalPorts`.
    template <typename T>
    concept SignalModelData =
        requires(const T& data) {
          typename T::IdxT;
          typename T::SignalInputs;
          typename T::SignalOutputs;
          data.signal_inputs;
          data.signal_outputs;
        }
        && Utilities::SizedEnum<typename T::SignalInputs>
        && Utilities::SizedEnum<typename T::SignalOutputs>;
  } // namespace Signals
} // namespace GridKit
