#pragma once

#include <cstddef>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit::Gas
{
  /// Shared terminal pressure and mass balance at a gas node.
  template <typename scalar_type, typename index_type>
  class Node : public PhasorDynamics::Component<scalar_type, index_type>
  {
  private:
    using ScalarT    = scalar_type;
    using IdxT       = index_type;
    using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
    using RealT      = typename ComponentT::RealT;

  public:
    /// Signed mass flow into the node. The local index survives vector rebinding.
    struct Flow
    {
      const ComponentT& component;
      IdxT              local_index;
      RealT             sign;

      ScalarT value() const
      {
        return sign * component.y().getData()[local_index];
      }

      IdxT variableIndex() const
      {
        return component.getVariableIndices()[static_cast<size_t>(local_index)];
      }
    };

    /// Coefficients of the pressure-dependent storage C(p) in seconds.
    struct StorageCoefficients
    {
      RealT constant{};
      RealT slope{};

      ScalarT value(const ScalarT& p) const
      {
        return constant + slope * p;
      }
    };

    int setGridKitComponentID(IdxT component_id) override final
    {
      this->gridkit_component_id_ = component_id;
      return 0;
    }

    /// Pressure supplied by the operating point, independent of initialization order.
    virtual RealT initialPressure() const = 0;

    virtual ScalarT pressure() const     = 0;
    virtual ScalarT pressureRate() const = 0;

    /// Global pressure column, or INVALID_INDEX for a prescribed pressure.
    virtual IdxT pressureIndex() const = 0;

    /**
     * @brief Register a terminal once when connecting the network.
     * @param[in] flow Component flow signed into this node.
     * @param[in] storage Terminal contribution to the node's storage.
     * @pre The contributing component outlives the use of its flow.
     */
    virtual void addFlow(const Flow& flow, StorageCoefficients storage)
    {
      flows_.push_back(flow);
      storage_.constant += storage.constant;
      storage_.slope    += storage.slope;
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

    StorageCoefficients storage_;
    std::vector<Flow>   flows_;
  };
} // namespace GridKit::Gas
