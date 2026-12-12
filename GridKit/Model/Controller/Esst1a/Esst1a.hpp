/**
 * @file Esst1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE type ST1A excitation system.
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
      /// Parameters of an `Esst1a`
      enum class Esst1aParameters : size_t
      {
        UEL,   ///< Underexcitation limiter input: 1 summing, 2 input gate, 3 output gate, 0 none
        VOS,   ///< Stabilizer input: 1 voltage error, 2 regulator output
        Tr,    ///< \f$T_R\f$ Time constant for voltage sensing [s]
        Vimax, ///< \f$V_I^{\max}\f$ Maximum voltage error [p.u.]
        Vimin, ///< \f$V_I^{\min}\f$ Minimum voltage error [p.u.]
        Tc,    ///< \f$T_C\f$ Numerator time constant of the first lead-lag [s]
        Tb,    ///< \f$T_B\f$ Denominator time constant of the first lead-lag [s]
        Tc1,   ///< \f$T_{C1}\f$ Numerator time constant of the second lead-lag [s]
        Tb1,   ///< \f$T_{B1}\f$ Denominator time constant of the second lead-lag [s]
        Ka,    ///< \f$K_A\f$ Voltage regulator gain [p.u.]
        Ta,    ///< \f$T_A\f$ Voltage regulator time constant [s]
        Vamax, ///< \f$V_A^{\max}\f$ Maximum voltage regulator output [p.u.]
        Vamin, ///< \f$V_A^{\min}\f$ Minimum voltage regulator output [p.u.]
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage per unit of terminal voltage [p.u.]
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage per unit of terminal voltage [p.u.]
        Kc,    ///< \f$K_C\f$ Rectifier loading factor [p.u.]
        Kf,    ///< \f$K_F\f$ Coefficient for feedback [p.u.]
        Tf,    ///< \f$T_F\f$ Time constant for feedback [s]
        Klr,   ///< \f$K_{\mathrm{LR}}\f$ Field current limiter gain [p.u.]
        Ilr,   ///< \f$I_{\mathrm{LR}}\f$ Field current limit [p.u.]
      };

      /// Inputs of an `Esst1a`, each in per unit
      enum class Esst1aInputs : size_t
      {
        vt,   ///< \f$V_t\f$ Terminal voltage
        ifd,  ///< \f$I_{\mathrm{fd}}\f$ Field current on the exciter base
        vref, ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,   ///< \f$V_S\f$ Stabilizer signal
        vuel, ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
        voel, ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal
      };

      /// Internal variables of an `Esst1a`, each in per unit
      enum class Esst1aInternalVariables : size_t
      {
        vc,   ///< \f$V_C\f$ Sensed terminal voltage
        xll,  ///< \f$x_{\mathrm{LL}}\f$ First lead-lag state
        xll1, ///< \f$x_{\mathrm{LL1}}\f$ Second lead-lag state
        va,   ///< \f$V_A\f$ Voltage regulator output
        xf,   ///< \f$x_F\f$ Stabilizing feedback state
        vi,   ///< \f$V_I\f$ Limited voltage error
        vll,  ///< \f$V_{\mathrm{LL}}\f$ First lead-lag output
        vg,   ///< \f$V_G\f$ Regulator output after the limiters
        efd,  ///< \f$E_{\mathrm{fd}}\f$ Field voltage
      };

      /// IEEE type ST1A excitation system
      template <typename RealT, typename IdxT>
      struct Esst1a
      {
        using Parameters        = Esst1aParameters;
        using Inputs            = Esst1aInputs;
        using InternalVariables = Esst1aInternalVariables;

        IdxT  UEL{1};
        IdxT  VOS{1};
        RealT Tr{ZERO<RealT>};
        RealT Vimax{ONE<RealT>};
        RealT Vimin{-ONE<RealT>};
        RealT Tc{ONE<RealT>};
        RealT Tb{10.0};
        RealT Tc1{ZERO<RealT>};
        RealT Tb1{ZERO<RealT>};
        RealT Ka{200.0};
        RealT Ta{0.02};
        RealT Vamax{10.0};
        RealT Vamin{-10.0};
        RealT Vrmax{5.0};
        RealT Vrmin{-5.0};
        RealT Kc{0.05};
        RealT Kf{ZERO<RealT>};
        RealT Tf{ONE<RealT>};
        RealT Klr{ZERO<RealT>};
        RealT Ilr{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::UEL, &Esst1a::UEL},
                                               Parameter{Parameters::VOS, &Esst1a::VOS},
                                               Parameter{Parameters::Tr, &Esst1a::Tr},
                                               Parameter{Parameters::Vimax, &Esst1a::Vimax},
                                               Parameter{Parameters::Vimin, &Esst1a::Vimin},
                                               Parameter{Parameters::Tc, &Esst1a::Tc},
                                               Parameter{Parameters::Tb, &Esst1a::Tb},
                                               Parameter{Parameters::Tc1, &Esst1a::Tc1},
                                               Parameter{Parameters::Tb1, &Esst1a::Tb1},
                                               Parameter{Parameters::Ka, &Esst1a::Ka},
                                               Parameter{Parameters::Ta, &Esst1a::Ta},
                                               Parameter{Parameters::Vamax, &Esst1a::Vamax},
                                               Parameter{Parameters::Vamin, &Esst1a::Vamin},
                                               Parameter{Parameters::Vrmax, &Esst1a::Vrmax},
                                               Parameter{Parameters::Vrmin, &Esst1a::Vrmin},
                                               Parameter{Parameters::Kc, &Esst1a::Kc},
                                               Parameter{Parameters::Kf, &Esst1a::Kf},
                                               Parameter{Parameters::Tf, &Esst1a::Tf},
                                               Parameter{Parameters::Klr, &Esst1a::Klr},
                                               Parameter{Parameters::Ilr, &Esst1a::Ilr}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tr`, `Tb`, `Tb1`, `Ta` and `Tf` [s]
        static constexpr IdxT  SUMMING_UEL{1};                ///< `UEL` that adds the limiter signal to the voltage error
        static constexpr IdxT  INPUT_GATE_UEL{2};             ///< `UEL` that gates the voltage error
        static constexpr IdxT  OUTPUT_GATE_UEL{3};            ///< `UEL` that gates the regulator output
        static constexpr IdxT  ERROR_VOS{1};                  ///< `VOS` that adds the stabilizer signal to the voltage error
        static constexpr IdxT  OUTPUT_VOS{2};                 ///< `VOS` that adds it to the regulator output

        RealT uel_on{ZERO<RealT>};     ///< One if the limiter signal is added to the voltage error
        RealT uel_in_on{ZERO<RealT>};  ///< One if it gates the voltage error
        RealT uel_out_on{ZERO<RealT>}; ///< One if it gates the regulator output
        RealT vs_on{ZERO<RealT>};      ///< One if the stabilizer signal is added to the voltage error
        RealT vs_out_on{ZERO<RealT>};  ///< One if it is added to the regulator output

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Esst1aInternalVariables order
        enum : size_t
        {
          VC   = static_cast<size_t>(InternalVariables::vc),
          XLL  = static_cast<size_t>(InternalVariables::xll),
          XLL1 = static_cast<size_t>(InternalVariables::xll1),
          VA   = static_cast<size_t>(InternalVariables::va),
          XF   = static_cast<size_t>(InternalVariables::xf),
          VI   = static_cast<size_t>(InternalVariables::vi),
          VLL  = static_cast<size_t>(InternalVariables::vll),
          VG   = static_cast<size_t>(InternalVariables::vg),
          EFD  = static_cast<size_t>(InternalVariables::efd),
        };

        // Indices of the inputs, in Esst1aInputs order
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
