#pragma once

#include <cmath>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  class Compressor;
  template <typename scalar_type, typename index_type>
  class Injection;
  template <typename scalar_type, typename index_type>
  class Pipe;

  /// Common pressure and signed mass flows at a gas node.
  template <typename scalar_type, typename index_type>
  class Node : public PhasorDynamics::Component<scalar_type, index_type>
  {
    using ScalarT    = scalar_type;
    using IdxT       = index_type;
    using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
    using RealT      = typename ComponentT::RealT;

    friend class Compressor<ScalarT, IdxT>;
    friend class Injection<ScalarT, IdxT>;
    friend class Pipe<ScalarT, IdxT>;

    // Local indices remain valid when the system rebinds component vectors.
    struct Flow
    {
      const ComponentT* component;
      IdxT              index;
      RealT             sign;

      ScalarT value() const
      {
        return sign * component->y().getData()[index];
      }

      IdxT variableIndex() const
      {
        return component->getVariableIndices()[static_cast<size_t>(index)];
      }
    };

  public:
    int setGridKitComponentID(IdxT component_id) override final
    {
      this->gridkit_component_id_ = component_id;
      return 0;
    }

    virtual RealT   initialPressure() const = 0;
    virtual ScalarT pressure() const        = 0;
    virtual IdxT    pressureIndex()         = 0;
    virtual ScalarT pressureRate() const    = 0;

  private:
    virtual void addFlow(const Flow& flow, RealT storage_constant, RealT storage_slope)
    {
      flows_.push_back(flow);
      storage_constant_ += storage_constant;
      storage_slope_    += storage_slope;
    }

  protected:
    void verifyStorage(Model::ConfigurationChecks& checks) const
    {
      checks.check(std::isfinite(storage_constant_) && storage_constant_ > 0 && std::isfinite(storage_slope_),
                   "invalid connected pipe storage");
    }

    ScalarT storage(const ScalarT& p) const
    {
      return storage_constant_ + storage_slope_ * p;
    }

    ScalarT netFlow() const
    {
      ScalarT m{0.0};
      for (const auto& flow : flows_)
      {
        m += flow.value();
      }
      return m;
    }

    RealT             storage_constant_{0};
    RealT             storage_slope_{0};
    std::vector<Flow> flows_;
  };
} // namespace GridKit::Gas
