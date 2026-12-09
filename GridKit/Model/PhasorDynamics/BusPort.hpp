#pragma once

#include <cassert>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Connection to a typed terminal (an electrical bus by default).
    template <typename scalar_type, typename index_type, typename terminal_type = BusBase<scalar_type, index_type>>
    class BusPort
    {
      using BusT = terminal_type;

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
