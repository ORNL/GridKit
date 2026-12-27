#pragma once

#include <cassert>

#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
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
        indices[0] = INVALID_INDEX<IdxT>;
        indices[1] = INVALID_INDEX<IdxT>;
        if (connected() && bus_->size() == 2)
        {
          indices[0] = bus_->getVariableIndex(0);
          indices[1] = bus_->getVariableIndex(1);
        }
        else if (const auto* bus = dynamic_cast<const BusSignalVoltageIn<ScalarT, IdxT>*>(bus_))
        {
          const auto& vr = bus->getPorts().in.template get<BusSignalInputs::vr>();
          const auto& vi = bus->getPorts().in.template get<BusSignalInputs::vi>();
          indices[0]     = vr.linked() ? vr.getSignalIndex() : INVALID_INDEX<IdxT>;
          indices[1]     = vi.linked() ? vi.getSignalIndex() : INVALID_INDEX<IdxT>;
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
