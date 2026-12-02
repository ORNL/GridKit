/**
 * @file BusImpl.hpp
 * @brief Definition of an optimal power flow bus.
 */

#pragma once

#include <cmath>
#include <format>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(const ModelDataT& data)
      : ComponentT(std::type_identity<Bus>{}, std::format("bus {}", data.bus_id))
    {
    }

    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::setVoltageLimits(RealT Vmin, RealT Vmax)
    {
      Vmin_ = Vmin;
      Vmax_ = Vmax;
    }

    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::setReference()
    {
      reference_ = true;
    }

    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::setStartAngle(RealT angle)
    {
      angle_ = angle;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bus<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bus");
      checks.check(Vmin_ >= ZERO<RealT>, "Vmin must be nonnegative");
      checks.check(Vmax_ >= Vmin_, "Vmax must not be less than Vmin");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::tagInequality()
    {
      const auto P   = static_cast<size_t>(BusInternalConstraints::P);
      const auto Q   = static_cast<size_t>(BusInternalConstraints::Q);
      const auto VM2 = static_cast<size_t>(BusInternalConstraints::VM2);

      tag_[P]   = false;
      tag_[Q]   = false;
      tag_[VM2] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::initialize()
    {
      const auto VR  = static_cast<size_t>(BusInternalVariables::VR);
      const auto VI  = static_cast<size_t>(BusInternalVariables::VI);
      const auto VM2 = static_cast<size_t>(BusInternalConstraints::VM2);

      ScalarT* x       = x_.getData();
      RealT*   x_lower = x_lower_.getData();
      RealT*   x_upper = x_upper_.getData();
      RealT*   g_lower = g_lower_.getData();
      RealT*   g_upper = g_upper_.getData();

      x[VR] = std::cos(angle_);
      x[VI] = std::sin(angle_);

      if (reference_)
      {
        x_lower[VI] = ZERO<RealT>;
        x_upper[VI] = ZERO<RealT>;
      }

      g_upper[VM2] = Vmax_ * Vmax_;
      if (Vmin_ > ZERO<RealT>)
      {
        g_lower[VM2] = Vmin_ * Vmin_;
      }
      return 0;
    }

    /// The squared voltage magnitude; the devices at the bus contribute its power balance
    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    Bus<scalar_type, index_type>::internalConstraints(const ScalarT*                  x,
                                                      [[maybe_unused]] const ScalarT* external,
                                                      ScalarT*                        g) const
    {
      const auto VR  = static_cast<size_t>(BusInternalVariables::VR);
      const auto VI  = static_cast<size_t>(BusInternalVariables::VI);
      const auto VM2 = static_cast<size_t>(BusInternalConstraints::VM2);

      g[VM2] = x[VR] * x[VR] + x[VI] * x[VI];
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
