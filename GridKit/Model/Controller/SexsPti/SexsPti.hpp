/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a simplified excitation system.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Parameter.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `SexsPti`
      enum class SexsPtiParameters : size_t
      {
        Ta,     ///< \f$T_A\f$ Numerator time constant of lead-lag block [s]
        Tb,     ///< \f$T_B\f$ Denominator time constant of lead-lag block [s]
        Te,     ///< \f$T_E\f$ Exciter field time constant [s]
        K,      ///< \f$K\f$ Voltage regulator gain [p.u.]
        Efdmax, ///< \f$E_{\mathrm{fd}}^{\max}\f$ Maximum excitation output [p.u.]
        Efdmin, ///< \f$E_{\mathrm{fd}}^{\min}\f$ Minimum excitation output [p.u.]
      };

      /// Inputs of a `SexsPti`, each in per unit
      enum class SexsPtiInputs : size_t
      {
        vt,   ///< \f$V_t\f$ Terminal voltage
        vref, ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,   ///< \f$V_S\f$ Stabilizer signal
        vuel, ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
        voel, ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal
      };

      /// Internal variables of a `SexsPti`, each in per unit
      enum class SexsPtiInternalVariables : size_t
      {
        vr,  ///< \f$V_R\f$ Lead-lag block state
        efd, ///< \f$E_{\mathrm{fd}}\f$ Field voltage
        vtr, ///< \f$V_{\mathrm{tr}}\f$ Terminal voltage error
      };

      /// Simplified excitation system
      template <typename RealT>
      struct SexsPti
      {
        using Parameters        = SexsPtiParameters;
        using Inputs            = SexsPtiInputs;
        using InternalVariables = SexsPtiInternalVariables;

        RealT Ta{ZERO<RealT>};
        RealT Tb{ZERO<RealT>};
        RealT Te{ZERO<RealT>};
        RealT K{ZERO<RealT>};
        RealT Efdmax{ZERO<RealT>};
        RealT Efdmin{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Ta, &SexsPti::Ta},
                                               Parameter{Parameters::Tb, &SexsPti::Tb},
                                               Parameter{Parameters::Te, &SexsPti::Te},
                                               Parameter{Parameters::K, &SexsPti::K},
                                               Parameter{Parameters::Efdmax, &SexsPti::Efdmax},
                                               Parameter{Parameters::Efdmin, &SexsPti::Efdmin}};

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in SexsPtiInternalVariables order
        enum : size_t
        {
          VR  = static_cast<size_t>(InternalVariables::vr),
          EFD = static_cast<size_t>(InternalVariables::efd),
          VTR = static_cast<size_t>(InternalVariables::vtr),
        };

        // Indices of the inputs, in SexsPtiInputs order
        enum : size_t
        {
          VT   = static_cast<size_t>(Inputs::vt),
          VREF = static_cast<size_t>(Inputs::vref),
          VS   = static_cast<size_t>(Inputs::vs),
          VUEL = static_cast<size_t>(Inputs::vuel),
          VOEL = static_cast<size_t>(Inputs::voel),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
