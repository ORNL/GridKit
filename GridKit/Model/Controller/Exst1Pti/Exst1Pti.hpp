/**
 * @file Exst1Pti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a static excitation system.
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
      /// Parameters of an `Exst1Pti`
      enum class Exst1PtiParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Time constant for voltage sensing [s]
        Vimax, ///< \f$V_I^{\max}\f$ Maximum voltage error [p.u.]
        Vimin, ///< \f$V_I^{\min}\f$ Minimum voltage error [p.u.]
        Tc,    ///< \f$T_C\f$ Numerator time constant of the lead-lag [s]
        Tb,    ///< \f$T_B\f$ Denominator time constant of the lead-lag [s]
        Ka,    ///< \f$K_A\f$ Voltage regulator gain [p.u.]
        Ta,    ///< \f$T_A\f$ Voltage regulator time constant [s]
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage per unit of terminal voltage [p.u.]
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage per unit of terminal voltage [p.u.]
        Kc,    ///< \f$K_C\f$ Rectifier loading factor [p.u.]
        Kf,    ///< \f$K_F\f$ Coefficient for feedback [p.u.]
        Tf,    ///< \f$T_F\f$ Time constant for feedback [s]
      };

      /// Inputs of an `Exst1Pti`, each in per unit
      enum class Exst1PtiInputs : size_t
      {
        vt,   ///< \f$V_t\f$ Terminal voltage
        ifd,  ///< \f$I_{\mathrm{fd}}\f$ Field current on the exciter base
        vref, ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,   ///< \f$V_S\f$ Stabilizer signal
        vuel, ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
        voel, ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal
      };

      /// Internal variables of an `Exst1Pti`, each in per unit
      enum class Exst1PtiInternalVariables : size_t
      {
        vc,  ///< \f$V_C\f$ Sensed terminal voltage
        xll, ///< \f$x_{\mathrm{LL}}\f$ Lead-lag state
        va,  ///< \f$V_A\f$ Voltage regulator output
        xf,  ///< \f$x_F\f$ Stabilizing feedback state
        vi,  ///< \f$V_I\f$ Limited voltage error
        efd, ///< \f$E_{\mathrm{fd}}\f$ Field voltage
      };

      /// Static excitation system
      template <typename RealT>
      struct Exst1Pti
      {
        using Parameters        = Exst1PtiParameters;
        using Inputs            = Exst1PtiInputs;
        using InternalVariables = Exst1PtiInternalVariables;

        RealT Tr{0.02};
        RealT Vimax{0.2};
        RealT Vimin{-0.2};
        RealT Tc{ONE<RealT>};
        RealT Tb{10.0};
        RealT Ka{200.0};
        RealT Ta{0.02};
        RealT Vrmax{5.0};
        RealT Vrmin{-5.0};
        RealT Kc{0.05};
        RealT Kf{ZERO<RealT>};
        RealT Tf{ONE<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tr, &Exst1Pti::Tr},
                                               Parameter{Parameters::Vimax, &Exst1Pti::Vimax},
                                               Parameter{Parameters::Vimin, &Exst1Pti::Vimin},
                                               Parameter{Parameters::Tc, &Exst1Pti::Tc},
                                               Parameter{Parameters::Tb, &Exst1Pti::Tb},
                                               Parameter{Parameters::Ka, &Exst1Pti::Ka},
                                               Parameter{Parameters::Ta, &Exst1Pti::Ta},
                                               Parameter{Parameters::Vrmax, &Exst1Pti::Vrmax},
                                               Parameter{Parameters::Vrmin, &Exst1Pti::Vrmin},
                                               Parameter{Parameters::Kc, &Exst1Pti::Kc},
                                               Parameter{Parameters::Kf, &Exst1Pti::Kf},
                                               Parameter{Parameters::Tf, &Exst1Pti::Tf}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tr`, `Tb`, `Ta` and `Tf` [s]

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Exst1PtiInternalVariables order
        enum : size_t
        {
          VC  = static_cast<size_t>(InternalVariables::vc),
          XLL = static_cast<size_t>(InternalVariables::xll),
          VA  = static_cast<size_t>(InternalVariables::va),
          XF  = static_cast<size_t>(InternalVariables::xf),
          VI  = static_cast<size_t>(InternalVariables::vi),
          EFD = static_cast<size_t>(InternalVariables::efd),
        };

        // Indices of the inputs, in Exst1PtiInputs order
        enum : size_t
        {
          VT   = static_cast<size_t>(Inputs::vt),
          IFD  = static_cast<size_t>(Inputs::ifd),
          VREF = static_cast<size_t>(Inputs::vref),
          VS   = static_cast<size_t>(Inputs::vs),
          VUEL = static_cast<size_t>(Inputs::vuel),
          VOEL = static_cast<size_t>(Inputs::voel),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
