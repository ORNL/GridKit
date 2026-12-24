/**
 * @file SignalPorts.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Input and output signal ports of a component.
 */

#pragma once

#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalInlet.hpp>
#include <GridKit/Model/Signals/SignalModelData.hpp>
#include <GridKit/Model/Signals/SignalOutlet.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit
{
  namespace Signals
  {
    /// Set of input and output signal ports for a component.
    template <typename scalar_type, SignalModelData model_data_type>
    struct SignalPorts
    {
      using ScalarT             = scalar_type;
      using ModelDataT          = model_data_type;
      using IdxT                = ModelDataT::IdxT;
      using SignalInletEnumT    = ModelDataT::SignalInputs;
      using SignalOutletEnumT   = ModelDataT::SignalOutputs;
      using SignalInletT        = SignalInlet<ScalarT, IdxT>;
      using SignalOutletT       = SignalOutlet<ScalarT, IdxT>;
      using SignalConnectorSetT = SignalConnectorSet<ScalarT, IdxT>;

      Utilities::EnumMap<SignalInletEnumT, SignalInletT>   in;
      Utilities::EnumMap<SignalOutletEnumT, SignalOutletT> out;

      SignalPorts() = default;

      /// Connect this component's ports using the signal IDs in its model data.
      void connect(const ModelDataT& data, SignalConnectorSetT& signal_connectors)
      {
        for (auto key : Utilities::enum_values<SignalInletEnumT>())
        {
          if (data.signal_inputs.contains(key))
          {
            in[key].connect(signal_connectors[data.signal_inputs.at(key)]);
          }
        }
        for (auto key : Utilities::enum_values<SignalOutletEnumT>())
        {
          if (data.signal_outputs.contains(key))
          {
            out[key].connect(signal_connectors[data.signal_outputs.at(key)]);
          }
        }
      }
    };
  } // namespace Signals
} // namespace GridKit
