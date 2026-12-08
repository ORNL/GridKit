
#pragma once

#include <memory>

#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type = double, typename index_type = int>
    class BusFactory
    {
    private:
      using ScalarT        = scalar_type;
      using IdxT           = index_type;
      using RealT          = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
      using BusData        = GridKit::PhasorDynamics::BusData<RealT, IdxT>;
      using BusTypeT       = typename GridKit::PhasorDynamics::BusData<RealT, IdxT>::BusType;

    public:
      BusFactory() = delete;

      static BusBase<ScalarT, IdxT>* create(const BusData& data, SignalNodeSetT& signal_nodes)
      {
        switch (data.bus_type)
        {
        case BusTypeT::DEFAULT:
          return new Bus<ScalarT, IdxT>(data);
        case BusTypeT::SLACK:
          return new BusInfinite<ScalarT, IdxT>(data);
        case BusTypeT::SIGNAL_VOLTAGE_IN:
          return createSignalBus<BusSignalVoltageIn<ScalarT, IdxT>>(data, signal_nodes);
        case BusTypeT::SIGNAL_VOLTAGE_OUT:
          return createSignalBus<BusSignalVoltageOut<ScalarT, IdxT>>(data, signal_nodes);
        default:
          ::GridKit::Utilities::Logger::error() << "Bus type " << static_cast<int>(data.bus_type) << " unrecognized.\n";
          return nullptr;
        }
      }

    private:
      template <typename BusT>
      static BusT* createSignalBus(const BusData& data, SignalNodeSetT& signal_nodes)
      {
        auto bus = std::make_unique<BusT>(data);
        bus->getPorts().connect(data, signal_nodes);
        return bus.release();
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
