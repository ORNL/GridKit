/**
 * @file SignalPorts.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Input and output signal ports of a component.
 */

#pragma once

#include <GridKit/Model/DataReader.hpp>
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

      /// Port names are also the model's initial-value names.
      void setInitialValues(const Model::InitialValueReader<ModelDataT>& values)
      {
        for (auto key : Utilities::enum_values<SignalInletEnumT>())
        {
          in[key].setInitialValue(values.readSignal(key));
        }
        for (auto key : Utilities::enum_values<SignalOutletEnumT>())
        {
          out[key].setInitialValue(values.readSignal(key));
        }
      }

      /// Connect this component's ports using the signal IDs in its model data.
      void connect(const ModelDataT& data, SignalConnectorSetT& signal_connectors)
      {
        for (auto& [variable, id] : data.signal_inputs)
        {
          in[variable].connect(signal_connectors[id]);
        }
        for (auto& [variable, id] : data.signal_outputs)
        {
          out[variable].connect(signal_connectors[id]);
        }
      }
    };
  } // namespace Signals
} // namespace GridKit
