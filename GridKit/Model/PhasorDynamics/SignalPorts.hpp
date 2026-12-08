/**
 * @file SignalPorts.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Input and output signal ports of a component.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalIn.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalOut.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Visit the signal connections declared in a component's case data.
    template <typename Data, typename Input, typename Output>
    void visitSignalConnections(const Data& data, Input&& input, Output&& output)
    {
      for (const auto& [port, id] : data.signal_inputs)
      {
        input(port, id);
      }
      for (const auto& [port, id] : data.signal_outputs)
      {
        output(port, id);
      }
    }

    /// Set of input and output signal ports for a component.
    template <typename scalar_type, ModelData model_data_type>
    struct SignalPorts
    {
      using ScalarT        = scalar_type;
      using ModelDataT     = model_data_type;
      using IdxT           = ModelDataT::IdxT;
      using SignalInEnumT  = ModelDataT::SignalInputs;
      using SignalOutEnumT = ModelDataT::SignalOutputs;
      using SignalInT      = SignalIn<ScalarT, IdxT>;
      using SignalOutT     = SignalOut<ScalarT, IdxT>;
      using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;

      Utilities::EnumMap<SignalInEnumT, SignalInT>   in;
      Utilities::EnumMap<SignalOutEnumT, SignalOutT> out;

      SignalPorts() = default;

      /// Connect this component's ports using the signal IDs in its model data.
      void connect(const ModelDataT& data, SignalNodeSetT& signal_nodes)
      {
        visitSignalConnections(data, [&](auto port, auto id)
                               { in[port].connect(signal_nodes[id]); },
                               [&](auto port, auto id)
                               { out[port].connect(signal_nodes[id]); });
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
