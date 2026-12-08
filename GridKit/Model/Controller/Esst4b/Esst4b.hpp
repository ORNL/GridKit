/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE type ST4B excitation system.
 */

#pragma once

#include <cstddef>
#include <numbers>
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
      /// Parameters of an `Esst4b`
      enum class Esst4bParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Time constant for voltage sensing [s]
        Kpr,    ///< \f$K_{\mathrm{pr}}\f$ Voltage regulator proportional gain [p.u.]
        Kir,    ///< \f$K_{\mathrm{ir}}\f$ Voltage regulator integral gain [p.u./s]
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage regulator output [p.u.]
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage regulator output [p.u.]
        Ta,     ///< \f$T_A\f$ Voltage regulator time constant [s]
        Kpm,    ///< \f$K_{\mathrm{pm}}\f$ Field regulator proportional gain [p.u.]
        Kim,    ///< \f$K_{\mathrm{im}}\f$ Field regulator integral gain [p.u./s]
        Vmmax,  ///< \f$V_M^{\max}\f$ Maximum field regulator output [p.u.]
        Vmmin,  ///< \f$V_M^{\min}\f$ Minimum field regulator output [p.u.]
        Kg,     ///< \f$K_G\f$ Field voltage feedback gain [p.u.]
        Kp,     ///< \f$K_P\f$ Potential source gain magnitude [p.u.]
        Ki,     ///< \f$K_I\f$ Current source gain [p.u.]
        Vbmax,  ///< \f$V_B^{\max}\f$ Maximum rectifier source voltage [p.u.]
        Kc,     ///< \f$K_C\f$ Rectifier loading factor [p.u.]
        Xl,     ///< \f$X_L\f$ Potential source reactance [p.u.]
        ThetaP, ///< \f$\theta_P\f$ Potential source gain angle [deg]
        Vgmax,  ///< \f$V_G^{\max}\f$ Maximum field voltage feedback [p.u.]
      };

      /// Inputs of an `Esst4b`, each in per unit, with the voltage and the current on the machine rating
      enum class Esst4bInputs : size_t
      {
        vt,   ///< \f$V_t\f$ Terminal voltage
        vr,   ///< \f$V_r\f$ Real part of the terminal voltage
        vi,   ///< \f$V_i\f$ Imaginary part of the terminal voltage
        ir,   ///< \f$I_r\f$ Real part of the terminal current
        ii,   ///< \f$I_i\f$ Imaginary part of the terminal current
        ifd,  ///< \f$I_{\mathrm{fd}}\f$ Field current on the exciter base
        vref, ///< \f$V_{\mathrm{ref}}\f$ Voltage reference
        vs,   ///< \f$V_S\f$ Stabilizer signal
        vuel, ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal
        voel, ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal
      };

      /// Internal variables of an `Esst4b`, each in per unit
      enum class Esst4bInternalVariables : size_t
      {
        vc,  ///< \f$V_C\f$ Sensed terminal voltage
        xr,  ///< \f$x_R\f$ Voltage regulator integral state
        va,  ///< \f$V_A\f$ Voltage regulator output
        xm,  ///< \f$x_M\f$ Field regulator integral state
        vb,  ///< \f$V_B\f$ Rectifier source voltage
        efd, ///< \f$E_{\mathrm{fd}}\f$ Field voltage
      };

      /// IEEE type ST4B excitation system
      template <typename RealT>
      struct Esst4b
      {
        using Parameters        = Esst4bParameters;
        using Inputs            = Esst4bInputs;
        using InternalVariables = Esst4bInternalVariables;

        RealT Tr{ZERO<RealT>};
        RealT Kpr{ONE<RealT>};
        RealT Kir{ZERO<RealT>};
        RealT Vrmax{ONE<RealT>};
        RealT Vrmin{-ONE<RealT>};
        RealT Ta{ZERO<RealT>};
        RealT Kpm{ONE<RealT>};
        RealT Kim{ZERO<RealT>};
        RealT Vmmax{ONE<RealT>};
        RealT Vmmin{ZERO<RealT>};
        RealT Kg{ZERO<RealT>};
        RealT Kp{ONE<RealT>};
        RealT Ki{ZERO<RealT>};
        RealT Vbmax{999.0};
        RealT Kc{ZERO<RealT>};
        RealT Xl{ZERO<RealT>};
        RealT ThetaP{ZERO<RealT>};
        RealT Vgmax{999.0};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tr, &Esst4b::Tr},
                                               Parameter{Parameters::Kpr, &Esst4b::Kpr},
                                               Parameter{Parameters::Kir, &Esst4b::Kir},
                                               Parameter{Parameters::Vrmax, &Esst4b::Vrmax},
                                               Parameter{Parameters::Vrmin, &Esst4b::Vrmin},
                                               Parameter{Parameters::Ta, &Esst4b::Ta},
                                               Parameter{Parameters::Kpm, &Esst4b::Kpm},
                                               Parameter{Parameters::Kim, &Esst4b::Kim},
                                               Parameter{Parameters::Vmmax, &Esst4b::Vmmax},
                                               Parameter{Parameters::Vmmin, &Esst4b::Vmmin},
                                               Parameter{Parameters::Kg, &Esst4b::Kg},
                                               Parameter{Parameters::Kp, &Esst4b::Kp},
                                               Parameter{Parameters::Ki, &Esst4b::Ki},
                                               Parameter{Parameters::Vbmax, &Esst4b::Vbmax},
                                               Parameter{Parameters::Kc, &Esst4b::Kc},
                                               Parameter{Parameters::Xl, &Esst4b::Xl},
                                               Parameter{Parameters::ThetaP, &Esst4b::ThetaP},
                                               Parameter{Parameters::Vgmax, &Esst4b::Vgmax}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3};                          ///< Floor of `Tr` and `Ta` [s]
        static constexpr RealT RADIANS_PER_DEGREE = std::numbers::pi_v<RealT> / 180.0; ///< Unit of `ThetaP`

        /// Loading current, per unit of the source voltage, at which the rectifier regulation leaves its first line
        static constexpr RealT ARC_START = std::numbers::sqrt3_v<RealT> / FOUR<RealT>;
        /// Loading current, per unit of the source voltage, at which it enters its last line
        static constexpr RealT ARC_END{0.75};

        RealT kp_r{ZERO<RealT>}; ///< Real part of the potential source gain
        RealT kp_i{ZERO<RealT>}; ///< Imaginary part of the potential source gain

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Esst4bInternalVariables order
        enum : size_t
        {
          VC  = static_cast<size_t>(InternalVariables::vc),
          XR  = static_cast<size_t>(InternalVariables::xr),
          VA  = static_cast<size_t>(InternalVariables::va),
          XM  = static_cast<size_t>(InternalVariables::xm),
          VB  = static_cast<size_t>(InternalVariables::vb),
          EFD = static_cast<size_t>(InternalVariables::efd),
        };

        // Indices of the inputs, in Esst4bInputs order
        enum : size_t
        {
          VT   = static_cast<size_t>(Inputs::vt),
          VR   = static_cast<size_t>(Inputs::vr),
          VI   = static_cast<size_t>(Inputs::vi),
          IR   = static_cast<size_t>(Inputs::ir),
          II   = static_cast<size_t>(Inputs::ii),
          IFD  = static_cast<size_t>(Inputs::ifd),
          VREF = static_cast<size_t>(Inputs::vref),
          VS   = static_cast<size_t>(Inputs::vs),
          VUEL = static_cast<size_t>(Inputs::vuel),
          VOEL = static_cast<size_t>(Inputs::voel),
        };

        template <typename T>
        [[gnu::always_inline]] static T root(T x);

        template <typename T>
        [[gnu::always_inline]] T sourceVoltage(T vr, T vi, T ir, T ii, T ifd) const;
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
