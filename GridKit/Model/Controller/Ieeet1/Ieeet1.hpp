/**
 * @file Ieeet1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE type 1 excitation system.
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
      /// Parameters of a `Ieeet1`
      enum class Ieeet1Parameters : size_t
      {
        Tr,      ///< \f$T_R\f$ Time constant for voltage sensing [s]
        Ka,      ///< \f$K_A\f$ Coefficient for voltage regulation [p.u.]
        Ta,      ///< \f$T_A\f$ Time constant for voltage regulation [s]
        Ke,      ///< \f$K_E\f$ Exciter field resistance line slope margin [p.u.]
        Te,      ///< \f$T_E\f$ Time constant for excitation system [s]
        Kf,      ///< \f$K_F\f$ Coefficient for feedback [p.u.]
        Tf,      ///< \f$T_F\f$ Time constant for feedback [s]
        Vrmin,   ///< \f$V_R^{\min}\f$ Lower limit to voltage regulation [p.u.]
        Vrmax,   ///< \f$V_R^{\max}\f$ Upper limit to voltage regulation [p.u.]
        E1,      ///< \f$E_1\f$ First saturation voltage point [p.u.]
        E2,      ///< \f$E_2\f$ Second saturation voltage point [p.u.]
        Se1,     ///< \f$S_E(E_1)\f$ Saturation coefficient at \f$E_1\f$ [p.u.]
        Se2,     ///< \f$S_E(E_2)\f$ Saturation coefficient at \f$E_2\f$ [p.u.]
        Ispdlim, ///< \f$I_{\mathrm{spdlim}}\f$ Speed multiplier flag, 0 or 1
      };

      /// Inputs of an `Ieeet1`, each in per unit
      enum class Ieeet1Inputs : size_t
      {
        vt,    ///< \f$V_t\f$ Terminal voltage
        omega, ///< \f$\omega\f$ Rotor speed deviation
        vref,  ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,    ///< \f$V_S\f$ Stabilizer signal
        vuel,  ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
        voel,  ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal
      };

      /// Internal variables of an `Ieeet1`, each in per unit
      enum class Ieeet1InternalVariables : size_t
      {
        vts,  ///< \f$V_{\mathrm{ts}}\f$ Sensed terminal voltage
        vr,   ///< \f$V_R\f$ Voltage regulator output
        efdp, ///< \f$E_{\mathrm{fd}}'\f$ Field voltage before the speed multiplier
        vfx,  ///< \f$V_{\mathrm{fx}}\f$ Stabilizing feedback state
        vtr,  ///< \f$V_{\mathrm{tr}}\f$ Terminal voltage error
        vf,   ///< \f$V_F\f$ Stabilizing feedback
        ve,   ///< \f$V_E\f$ Exciter control voltage
        efd,  ///< \f$E_{\mathrm{fd}}\f$ Field voltage
        ksat, ///< \f$E_{\mathrm{fd}}'S(E_{\mathrm{fd}}')\f$ Saturation contribution
      };

      /// IEEE type 1 excitation system
      template <typename RealT>
      struct Ieeet1
      {
        using Parameters        = Ieeet1Parameters;
        using Inputs            = Ieeet1Inputs;
        using InternalVariables = Ieeet1InternalVariables;

        RealT Tr{ZERO<RealT>};
        RealT Ka{50.0};
        RealT Ta{0.04};
        RealT Ke{-0.06};
        RealT Te{0.6};
        RealT Kf{0.09};
        RealT Tf{1.46};
        RealT Vrmin{-ONE<RealT>};
        RealT Vrmax{ONE<RealT>};
        RealT E1{2.8};
        RealT E2{3.73};
        RealT Se1{0.04};
        RealT Se2{0.33};
        bool  Ispdlim{false};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tr, &Ieeet1::Tr},
                                               Parameter{Parameters::Ka, &Ieeet1::Ka},
                                               Parameter{Parameters::Ta, &Ieeet1::Ta},
                                               Parameter{Parameters::Ke, &Ieeet1::Ke},
                                               Parameter{Parameters::Te, &Ieeet1::Te},
                                               Parameter{Parameters::Kf, &Ieeet1::Kf},
                                               Parameter{Parameters::Tf, &Ieeet1::Tf},
                                               Parameter{Parameters::Vrmin, &Ieeet1::Vrmin},
                                               Parameter{Parameters::Vrmax, &Ieeet1::Vrmax},
                                               Parameter{Parameters::E1, &Ieeet1::E1},
                                               Parameter{Parameters::E2, &Ieeet1::E2},
                                               Parameter{Parameters::Se1, &Ieeet1::Se1},
                                               Parameter{Parameters::Se2, &Ieeet1::Se2},
                                               Parameter{Parameters::Ispdlim, &Ieeet1::Ispdlim}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tr`, `Ta`, `Te` and `Tf` [s]

        RealT spd_on{ZERO<RealT>}; ///< One with the speed multiplier
        RealT SA{ZERO<RealT>};     ///< Field voltage at which saturation begins
        RealT SB{ZERO<RealT>};     ///< Gain of the saturation

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Ieeet1InternalVariables order
        enum : size_t
        {
          VTS  = static_cast<size_t>(InternalVariables::vts),
          VR   = static_cast<size_t>(InternalVariables::vr),
          EFDP = static_cast<size_t>(InternalVariables::efdp),
          VFX  = static_cast<size_t>(InternalVariables::vfx),
          VTR  = static_cast<size_t>(InternalVariables::vtr),
          VF   = static_cast<size_t>(InternalVariables::vf),
          VE   = static_cast<size_t>(InternalVariables::ve),
          EFD  = static_cast<size_t>(InternalVariables::efd),
          KSAT = static_cast<size_t>(InternalVariables::ksat),
        };

        // Indices of the inputs, in Ieeet1Inputs order
        enum : size_t
        {
          VT    = static_cast<size_t>(Inputs::vt),
          OMEGA = static_cast<size_t>(Inputs::omega),
          VREF  = static_cast<size_t>(Inputs::vref),
          VS    = static_cast<size_t>(Inputs::vs),
          VUEL  = static_cast<size_t>(Inputs::vuel),
          VOEL  = static_cast<size_t>(Inputs::voel),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
