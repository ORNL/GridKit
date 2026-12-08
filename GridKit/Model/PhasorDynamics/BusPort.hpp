#pragma once

#include <cassert>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>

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
