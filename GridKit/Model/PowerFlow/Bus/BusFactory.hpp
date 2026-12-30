
#pragma once

#include <GridKit/Model/PowerFlow/Bus/BusPQ.hpp>
#include <GridKit/Model/PowerFlow/Bus/BusPV.hpp>
#include <GridKit/Model/PowerFlow/Bus/BusSlack.hpp>
#include <GridKit/Model/PowerFlow/PowerFlowData.hpp>

namespace GridKit
{

  template <typename scalar_type = double, typename index_type = int>
  class BusFactory
  {
  private:
    using ScalarT = scalar_type;
    using IdxT    = index_type;
    using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;
    using BusData = GridKit::PowerFlowData::BusData<RealT, IdxT>;

  public:
    BusFactory() = delete;

    static BaseBus<ScalarT, IdxT>* create(BusData& data)
    {
      BaseBus<ScalarT, IdxT>* bus = nullptr;
      switch (data.type)
      {
      case 1:
        bus = new BusPQ<ScalarT, IdxT>(data);
        break;
      case 2:
        bus = new BusPV<ScalarT, IdxT>(data);
        break;
      case 3:
        bus = new BusSlack<ScalarT, IdxT>(data);
        break;
      default:
        // Throw exception
        ::GridKit::Utilities::Logger::error() << "Bus type " << data.type << " unrecognized.\n";
      }
      return bus;
    }
  };

} // namespace GridKit
