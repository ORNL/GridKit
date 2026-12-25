/**
 * @file PwmData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT pulse-width modulation.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Pwm`
    enum class PwmParameters : size_t
    {
      fc,        ///< Carrier frequency [Hz]
      alignment, ///< Position of the pulse in the carrier period, from 0 to 1
      injection, ///< Whether three legs add a zero-sequence signal
      k0,        ///< Share of the zero state given to the upper switches
      mu,        ///< Smoothing scale of the switching edges [1/s]
    };

    /// Data of a `Pwm`
    template <typename RealT, typename IdxT>
    struct PwmData
    {
      using Parameters = PwmParameters;

      RealT fc{ZERO<RealT>};
      RealT alignment{HALF<RealT>};
      bool  injection{true};
      RealT k0{HALF<RealT>};
      RealT mu{240.0};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::fc, &PwmData::fc},
                                             Parameter{Parameters::alignment, &PwmData::alignment},
                                             Parameter{Parameters::injection, &PwmData::injection},
                                             Parameter{Parameters::k0, &PwmData::k0},
                                             Parameter{Parameters::mu, &PwmData::mu}};
    };
  } // namespace EMT
} // namespace GridKit
