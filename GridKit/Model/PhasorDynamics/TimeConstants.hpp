#pragma once

#include <atomic>
#include <initializer_list>

#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit::PhasorDynamics
{
  template <typename RealT>
  inline constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);

  /// Reset time constant of a relay timer.
  template <typename RealT>
  inline constexpr RealT TIMER_RESET_TIME = static_cast<RealT>(5.0e-3);

  /// Response time constant of a trip latch.
  template <typename RealT>
  inline constexpr RealT LATCH_TIME = static_cast<RealT>(5.0e-3);

  /// Apply the documented floor only to the lags selected by the model.
  template <const auto& manifest, typename RealT>
  void floorTimeConstants(std::initializer_list<RealT*> times)
  {
    static std::atomic_flag warned;
    for (auto* time : times)
    {
      if (*time < TIME_CONSTANT_MINIMUM<RealT>)
      {
        *time = TIME_CONSTANT_MINIMUM<RealT>;
        if (!warned.test_and_set())
        {
          Utilities::Logger::warning() << manifest.class_name << ": raised time constants below "
                                       << TIME_CONSTANT_MINIMUM<RealT> << " s to that minimum\n";
        }
      }
    }
  }
} // namespace GridKit::PhasorDynamics
