
#pragma once

#include <GridKit/Model/PowerFlow/Bus/BaseBus.hpp>
#include <GridKit/Model/PowerFlow/Generator/GeneratorPQ.hpp>
#include <GridKit/Model/PowerFlow/Generator/GeneratorPV.hpp>
#include <GridKit/Model/PowerFlow/Generator/GeneratorSlack.hpp>
#include <GridKit/Model/PowerFlow/PowerFlowData.hpp>

namespace GridKit
{

  template <typename scalar_type = double, typename index_type = int>
  class GeneratorFactory
  {
  private:
    using ScalarT = scalar_type;
    using IdxT    = index_type;
    using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;
    using GenData = GridKit::PowerFlowData::GenData<RealT, IdxT>;

  public:
    GeneratorFactory() = delete;

    static GeneratorBase<ScalarT, IdxT>* create(BaseBus<ScalarT, IdxT>* bus, GenData& data)
    {
      GeneratorBase<ScalarT, IdxT>* gen = nullptr;
      switch (bus->BusType())
      {
      case 1:
        gen = new GeneratorPQ<ScalarT, IdxT>(bus, data);
        break;
      case 2:
        gen = new GeneratorPV<ScalarT, IdxT>(bus, data);
        break;
      case 3:
        gen = new GeneratorSlack<ScalarT, IdxT>(bus, data);
        break;
      default:
        // Throw exception
        ::GridKit::Utilities::Logger::error() << "Generator type " << bus->BusType() << " unrecognized.\n";
      }
      return gen;
    }
  };

} // namespace GridKit
