
#pragma once

#include <format>
#include <memory>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type = double, typename index_type = int>
    class BusFactory
    {
    private:
      using ScalarT             = scalar_type;
      using IdxT                = index_type;
      using RealT               = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using BusData             = GridKit::PhasorDynamics::BusData<RealT, IdxT>;
      using BusTypeT            = typename GridKit::PhasorDynamics::BusData<RealT, IdxT>::BusType;

    public:
      BusFactory() = delete;

      static BusBase<ScalarT, IdxT>* create(const BusData& data, SignalConnectorSetT& signal_connectors)
      {
        if (data.bus_type != BusTypeT::DEFAULT
            && data.signal_inputs.contains(BusSignalInputs::fault))
        {
          throw std::invalid_argument(
              std::format("Bus {} has no fault input", data.bus_id));
        }

        switch (data.bus_type)
        {
        case BusTypeT::DEFAULT:
        {
          auto bus = std::make_unique<Bus<ScalarT, IdxT>>(data);
          bus->getPorts().connect(data, signal_connectors);
          return bus.release();
        }
        case BusTypeT::SLACK:
          return new BusInfinite<ScalarT, IdxT>(data);
        case BusTypeT::SIGNAL_VOLTAGE_IN:
        {
          auto* bus = new BusSignalVoltageIn<ScalarT, IdxT>(data);
          bus->getPorts().connect(data, signal_connectors);
          return bus;
        }
        case BusTypeT::SIGNAL_VOLTAGE_OUT:
        {
          auto* bus = new BusSignalVoltageOut<ScalarT, IdxT>(data);
          bus->getPorts().connect(data, signal_connectors);
          return bus;
        }
        default:
          // Throw exception
          ::GridKit::Utilities::Logger::error() << "Bus type " << static_cast<int>(data.bus_type) << " unrecognized.\n";
          return nullptr;
        }
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
