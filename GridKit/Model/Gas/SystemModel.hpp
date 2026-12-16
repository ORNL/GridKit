#pragma once

#include <GridKit/Model/Gas/CoupledSystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  class SystemModel final : public PhasorDynamics::SystemModel<scalar_type, index_type>
  {
    using ScalarT = scalar_type;
    using IdxT    = index_type;
    using RealT   = typename ScalarTraits<ScalarT>::RealT;
    using BaseT   = PhasorDynamics::SystemModel<ScalarT, IdxT>;
    using DataT   = SystemModelData<RealT, IdxT>;

    using BaseT::addBus;
    using BaseT::addComponent;
    using BaseT::addSubsystem;

  public:
    explicit SystemModel(const DataT& data);
    explicit SystemModel(const CoupledSystemModelData& data);

    int initialize() override;

  private:
    void addNetwork(const DataT& data);
  };
} // namespace GridKit::Gas
