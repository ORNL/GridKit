#pragma once

#include <cassert>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Representation of a connection to a @ref BusBase.
    template <typename scalar_type, typename index_type>
    class BusPort
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using BusT    = BusBase<ScalarT, IdxT>;

    public:
      void connect(BusT* bus) noexcept
      {
        assert(bus != nullptr);
        bus_ = bus;
      }

      bool connected() const noexcept
      {
        return bus_ != nullptr;
      }

      /// Map the two voltage inputs to their source columns, if any.
      void setVoltageIndices(IdxT* indices) const
      {
        if (!connected())
        {
          indices[0] = INVALID_INDEX<IdxT>;
          indices[1] = INVALID_INDEX<IdxT>;
          return;
        }
        const auto [vr, vi] = bus_->getVoltageIndices();
        indices[0]          = vr;
        indices[1]          = vi;
      }

      /// Only currents published individually keep their own signal index.
      void setCurrentIndices(IdxT* indices, const ScalarT* h, bool publish_ir = false, bool publish_ii = false) const
      {
        const auto [ir, ii] = bus_->getCurrentIndices();
        if (!publish_ir || indices[0] == INVALID_INDEX<IdxT>)
        {
          indices[0] = ir;
        }
        if (!publish_ii || indices[1] == INVALID_INDEX<IdxT>)
        {
          indices[1] = ii;
        }
        if (bus_->size() == 0 && bus_->parent_ != nullptr)
        {
          auto& sums = bus_->parent_->current_sums_;
          if (ir != INVALID_INDEX<IdxT>)
          {
            sums.at(ir).terms.emplace_back(indices[0], h);
          }
          if (ii != INVALID_INDEX<IdxT>)
          {
            sums.at(ii).terms.emplace_back(indices[1], h + 1);
          }
        }
      }

      bool visibleFrom(const SystemModel<ScalarT, IdxT>* system) const
      {
        while (system != nullptr)
        {
          if (system == bus_->parent_)
          {
            return true;
          }
          system = system->parent_;
        }
        return false;
      }

      /// A subsystem evaluated on its own leaves its ancestors' balances unchanged.
      bool canScatter() const
      {
        const auto* owner = bus_->parent_;
        return owner == nullptr || owner->subsystems_.empty() || owner->scattering_;
      }

      BusT* operator->() const noexcept
      {
        assert(connected());
        return bus_;
      }

    private:
      BusT* bus_{nullptr};
    };
  } // namespace PhasorDynamics
} // namespace GridKit
