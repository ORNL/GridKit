#pragma once

#include <set>

#include <GridKit/Model/Gas/GasComponent.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>

namespace GridKit::Gas
{
  /// One pressure state. Terminals refer to state slots so system rebinding is safe.
  template <typename ScalarT, typename IdxT>
  class PressureNode : public GasComponent<ScalarT, IdxT>
  {
  public:
    using RealT      = typename GasComponent<ScalarT, IdxT>::RealT;
    using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;

    ScalarT pressure() const
    {
      return this->y_.getData()[0];
    }

    /// Physical pressure rate for terminal flow monitors, including at withdrawal steps.
    virtual ScalarT pressureRate() const
    {
      if (const auto* source = suction())
      {
        return ratio_ * source->pressureRate();
      }
      return ScalarT{0.0};
    }

    void clearTerminals()
    {
      // Programmatically connected compressors must also terminate at a pressure boundary or junction.
      std::set<const PressureNode*> visited;
      for (auto* node = suction(); node; node = node->suction())
      {
        if (!visited.insert(node).second)
        {
          throw std::invalid_argument("Cyclic compressor suction connection");
        }
      }
      flows_.clear();
      constant_ = 0;
      slope_    = 0;
    }

    /// A pipe end contributes sign*m and storage (constant + slope*p).
    /// Injection uses the same flow connection with zero storage.
    void connectTerminal(ComponentT& owner, IdxT slot, RealT sign, RealT constant = 0, RealT slope = 0)
    {
      flows_.push_back({&owner, slot, sign});
      constant_ += constant;
      slope_    += slope;
      if (auto* source = suction())
      {
        source->connectTerminal(owner, slot, sign, ratio_ * constant, ratio_ * ratio_ * slope);
      }
    }

  protected:
    explicit PressureNode(RealT ratio = 1)
      : GasComponent<ScalarT, IdxT>(1), ratio_(ratio)
    {
    }

    ScalarT storage(const ScalarT& p) const
    {
      return constant_ + slope_ * p;
    }

    ScalarT netFlow() const
    {
      ScalarT flow{0.0};
      for (const auto& terminal : flows_)
      {
        flow += terminal.sign * terminal.owner->y().getData()[terminal.slot];
      }
      return flow;
    }

    struct TerminalFlow
    {
      ComponentT* owner;
      IdxT        slot;
      RealT       sign;
    };

    virtual PressureNode* suction() const
    {
      return nullptr;
    }

    RealT                     ratio_;
    RealT                     constant_{0};
    RealT                     slope_{0};
    std::vector<TerminalFlow> flows_;
  };
} // namespace GridKit::Gas
