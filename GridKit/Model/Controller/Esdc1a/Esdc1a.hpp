/**
 * @file Esdc1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE type DC1A excitation system.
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
      /// Parameters of a `Esdc1a`
      enum class Esdc1aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant [s]
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain [p.u.]
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant [s]
        Tb,     ///< \f$T_B\f$ Input lead-lag denominator time constant [s]
        Tc,     ///< \f$T_C\f$ Input lead-lag numerator time constant [s]
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output [p.u.]
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output [p.u.]
        Ke,     ///< \f$K_E\f$ Exciter field resistance line slope margin [p.u.]
        Te,     ///< \f$T_E\f$ Exciter time constant [s]
        Kf,     ///< \f$K_F\f$ Stabilizing feedback gain [p.u.]
        Tf1,    ///< \f$T_{F1}\f$ Stabilizing feedback time constant [s]
        Spdmlt, ///< \f$s_{\mathrm{spd}}\f$ Field-voltage speed-multiplier flag
        E1,     ///< \f$E_1\f$ First saturation voltage point [p.u.]
        Se1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at $E_1$ [p.u.]
        E2,     ///< \f$E_2\f$ Second saturation voltage point [p.u.]
        Se2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at $E_2$ [p.u.]
        UEL,    ///< \f$I_{\mathrm{uel}}\f$ Under-excitation limiter input-routing selector
        exclim, ///< \f$s_{\mathrm{lim}}\f$ Exciter field-voltage-state lower-limit flag
      };

      /// Inputs of an `Esdc1a`, each in per unit
      enum class Esdc1aInputs : size_t
      {
        vt,    ///< \f$V_t\f$ Terminal voltage
        omega, ///< \f$\omega\f$ Rotor speed deviation
        vref,  ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,    ///< \f$V_S\f$ Stabilizer signal
        vuel,  ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
      };

      /// Internal variables of an `Esdc1a`, each in per unit
      enum class Esdc1aInternalVariables : size_t
      {
        efdp, ///< \f$E_{\mathrm{fd}}'\f$ Exciter field-voltage state
        vc,   ///< \f$V_C\f$ Filtered terminal-voltage magnitude
        vr,   ///< \f$V_R\f$ Voltage-regulator output
        vf,   ///< \f$V_F\f$ Stabilizing feedback state
        xll,  ///< \f$x_{\mathrm{LL}}\f$ Input lead-lag denominator state
        ev,   ///< \f$e_V\f$ Voltage-error summing output
        vll,  ///< \f$V_{\mathrm{LL}}\f$ Input lead-lag output
        vhv,  ///< \f$V_{\mathrm{HV}}\f$ High-value gate output
        se,   ///< \f$s_e\f$ Saturation contribution
        vfe,  ///< \f$V_{\mathrm{FE}}\f$ Exciter feedback drive
        efd,  ///< \f$E_{\mathrm{fd}}\f$ Field voltage
      };

      /// IEEE type DC1A excitation system
      template <typename RealT, typename IdxT>
      struct Esdc1a
      {
        using Parameters        = Esdc1aParameters;
        using Inputs            = Esdc1aInputs;
        using InternalVariables = Esdc1aInternalVariables;

        RealT Tr{ZERO<RealT>};
        RealT Ka{40.0};
        RealT Ta{0.1};
        RealT Tb{ZERO<RealT>};
        RealT Tc{ZERO<RealT>};
        RealT Vrmax{ONE<RealT>};
        RealT Vrmin{-ONE<RealT>};
        RealT Ke{0.1};
        RealT Te{0.5};
        RealT Kf{0.05};
        RealT Tf1{0.7};
        bool  Spdmlt{false};
        RealT E1{2.8};
        RealT Se1{0.08};
        RealT E2{3.7};
        RealT Se2{0.33};
        IdxT  UEL{0};
        bool  exclim{true};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tr, &Esdc1a::Tr},
                                               Parameter{Parameters::Ka, &Esdc1a::Ka},
                                               Parameter{Parameters::Ta, &Esdc1a::Ta},
                                               Parameter{Parameters::Tb, &Esdc1a::Tb},
                                               Parameter{Parameters::Tc, &Esdc1a::Tc},
                                               Parameter{Parameters::Vrmax, &Esdc1a::Vrmax},
                                               Parameter{Parameters::Vrmin, &Esdc1a::Vrmin},
                                               Parameter{Parameters::Ke, &Esdc1a::Ke},
                                               Parameter{Parameters::Te, &Esdc1a::Te},
                                               Parameter{Parameters::Kf, &Esdc1a::Kf},
                                               Parameter{Parameters::Tf1, &Esdc1a::Tf1},
                                               Parameter{Parameters::Spdmlt, &Esdc1a::Spdmlt},
                                               Parameter{Parameters::E1, &Esdc1a::E1},
                                               Parameter{Parameters::Se1, &Esdc1a::Se1},
                                               Parameter{Parameters::E2, &Esdc1a::E2},
                                               Parameter{Parameters::Se2, &Esdc1a::Se2},
                                               Parameter{Parameters::UEL, &Esdc1a::UEL},
                                               Parameter{Parameters::exclim, &Esdc1a::exclim}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tr`, `Ta`, `Tb`, `Te` and `Tf1` [s]
        static constexpr IdxT  SUMMING_UEL{2};                ///< Least `UEL` that adds the limiter signal to the voltage error
        static constexpr IdxT  MAX_UEL{3};                    ///< Greatest `UEL`

        RealT spd_on{ZERO<RealT>}; ///< One with the speed multiplier
        RealT uel_on{ZERO<RealT>}; ///< One if the limiter signal is added to the voltage error
        RealT lim_on{ZERO<RealT>}; ///< One with the lower limit of the field-voltage state
        RealT SA{ZERO<RealT>};     ///< Field voltage at which saturation begins
        RealT SB{ZERO<RealT>};     ///< Gain of the saturation

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Esdc1aInternalVariables order
        enum : size_t
        {
          EFDP = static_cast<size_t>(InternalVariables::efdp),
          VC   = static_cast<size_t>(InternalVariables::vc),
          VR   = static_cast<size_t>(InternalVariables::vr),
          VF   = static_cast<size_t>(InternalVariables::vf),
          XLL  = static_cast<size_t>(InternalVariables::xll),
          EV   = static_cast<size_t>(InternalVariables::ev),
          VLL  = static_cast<size_t>(InternalVariables::vll),
          VHV  = static_cast<size_t>(InternalVariables::vhv),
          SE   = static_cast<size_t>(InternalVariables::se),
          VFE  = static_cast<size_t>(InternalVariables::vfe),
          EFD  = static_cast<size_t>(InternalVariables::efd),
        };

        // Indices of the inputs, in Esdc1aInputs order
        enum : size_t
        {
          VT    = static_cast<size_t>(Inputs::vt),
          OMEGA = static_cast<size_t>(Inputs::omega),
          VREF  = static_cast<size_t>(Inputs::vref),
          VS    = static_cast<size_t>(Inputs::vs),
          VUEL  = static_cast<size_t>(Inputs::vuel),
        };

        template <typename T>
        [[gnu::always_inline]] static T awmin(T x, T f, RealT xmin);
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
