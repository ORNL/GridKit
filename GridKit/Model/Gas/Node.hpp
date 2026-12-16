#pragma once

#include <cmath>
#include <set>
#include <stdexcept>
#include <vector>

#include <GridKit/Model/Gas/GasComponent.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>

namespace GridKit::Gas
{
  /// Common pressure and signed terminal contributions at a gas node.
  template <typename ScalarT, typename IdxT>
  class Node : public GasComponent<ScalarT, IdxT>
  {
  public:
    using RealT      = typename GasComponent<ScalarT, IdxT>::RealT;
    using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;

    virtual ScalarT pressure() const
    {
      return this->y_.getData()[0];
    }

    virtual IdxT pressureIndex()
    {
      return this->getVariableIndex(0);
    }

    virtual ScalarT pressureRate() const
    {
      return netFlow() / storage(pressure());
    }

    int initializePressureRate()
    {
      // Prescribed and algebraic pressures have no differential equation.
      if (this->size_ == 0 || suction())
      {
        return 0;
      }
      this->yp_.getData()[0] = static_cast<RealT>(pressureRate());
      return this->finishInitialization();
    }

    void clearTerminals()
    {
      std::set<const Node*> visited;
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

    /// A terminal contributes sign*m and storage C(p) = constant + slope*p.
    void connectTerminal(ComponentT& owner, IdxT slot, RealT sign, RealT constant = 0, RealT slope = 0)
    {
      flows_.push_back({&owner, slot, sign});
      constant_ += constant;
      slope_    += slope;
      if (auto* source = suction())
      {
        // The suction balance receives alpha*C(alpha*p).
        source->connectTerminal(owner, slot, sign, ratio_ * constant, ratio_ * ratio_ * slope);
      }
    }

  protected:
    explicit Node(IdxT size = 1, RealT ratio = 1)
      : GasComponent<ScalarT, IdxT>(size), ratio_(ratio)
    {
    }

    std::size_t terminalCount() const
    {
      return flows_.size();
    }

    void verifyStorage(Model::ConfigurationChecks& checks) const
    {
      checks.check(std::isfinite(constant_) && constant_ > 0 && std::isfinite(slope_),
                   "invalid connected pipe storage");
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

    ScalarT massBalance(const ScalarT& dp) const
    {
      return -storage(pressure()) * dp + netFlow();
    }

    int massBalanceJacobian()
    {
      this->beginJacobian(1 + static_cast<IdxT>(terminalCount()));
      const auto row = this->getResidualIndex(0);
      this->addPartial(row, pressureIndex(), -slope_ * this->yp_.getData()[0] - this->alpha_ * storage(pressure()));
      for (const auto& terminal : flows_)
      {
        this->addPartial(row, terminal.owner->getVariableIndex(terminal.slot), terminal.sign);
      }
      return this->constructCoo();
    }

    virtual Node* suction() const
    {
      return nullptr;
    }

    RealT ratio_;

  private:
    // Use state slots so rebinding system storage preserves the connections.
    struct TerminalFlow
    {
      ComponentT* owner;
      IdxT        slot;
      RealT       sign;
    };

    RealT                     constant_{0};
    RealT                     slope_{0};
    std::vector<TerminalFlow> flows_;
  };
} // namespace GridKit::Gas
