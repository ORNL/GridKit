#pragma once

#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit::Gas
{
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
    void addFlow(const Flow& flow)
    {
      flows_.push_back(flow);
    }

  protected:
    ScalarT netFlow() const
    {
      ScalarT m{0.0};
      for (const auto& flow : flows_)
      {
        m += flow.value();
      }
      return m;
    }

    std::vector<Flow> flows_;
  };
} // namespace GridKit::Gas
