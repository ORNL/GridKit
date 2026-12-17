/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an IEEE power system stabilizer.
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
      /// Parameters of a `Ieeest`
      enum class IeeestParameters : size_t
      {
        A1,     ///< \f$A_1\f$ Notch denominator coefficient [s]
        A2,     ///< \f$A_2\f$ Notch denominator coefficient [s^2]
        A3,     ///< \f$A_3\f$ Notch denominator coefficient [s]
        A4,     ///< \f$A_4\f$ Notch denominator coefficient [s^2]
        A5,     ///< \f$A_5\f$ Notch numerator coefficient [s]
        A6,     ///< \f$A_6\f$ Notch numerator coefficient [s^2]
        T1,     ///< \f$T_1\f$ Lead-lag 1 numerator time constant [s]
        T2,     ///< \f$T_2\f$ Lead-lag 1 denominator time constant [s]
        T3,     ///< \f$T_3\f$ Lead-lag 2 numerator time constant [s]
        T4,     ///< \f$T_4\f$ Lead-lag 2 denominator time constant [s]
        T5,     ///< \f$T_5\f$ Washout numerator time constant [s]
        T6,     ///< \f$T_6\f$ Washout denominator time constant [s]
        Ks,     ///< \f$K_\mathrm{s}\f$ Stabilizer gain [p.u.]
        Lsmin,  ///< \f$L_\mathrm{s}^{\min}\f$ Minimum stabilizer output limit [p.u.]
        Lsmax,  ///< \f$L_\mathrm{s}^{\max}\f$ Maximum stabilizer output limit [p.u.]
        Vcl,    ///< \f$V_\mathrm{cl}\f$ Lower cutout voltage, which is not supported [p.u.]
        Vcu,    ///< \f$V_\mathrm{cu}\f$ Upper cutout voltage, which is not supported [p.u.]
        Tdelay, ///< \f$T_\mathrm{delay}\f$ Input delay, which is not supported [s]
      };

      /// Inputs of an `Ieeest`
      enum class IeeestInputs : size_t
      {
        u, ///< \f$u\f$ Stabilizer input
      };

      /// Internal variables of an `Ieeest`
      enum class IeeestInternalVariables : size_t
      {
        x1,  ///< \f$x_1\f$ Notch-filter signal state
        x2,  ///< \f$x_2\f$ First derivative of the filtered signal
        x3,  ///< \f$x_3\f$ Second derivative of the filtered signal
        x4,  ///< \f$x_4\f$ Third derivative of the filtered signal
        x5,  ///< \f$x_5\f$ Lead-lag 1 state
        x6,  ///< \f$x_6\f$ Lead-lag 2 state
        x7,  ///< \f$x_7\f$ Washout state
        v4,  ///< \f$v_4\f$ Notch-filter output
        v5,  ///< \f$v_5\f$ Lead-lag 1 output
        v6,  ///< \f$v_6\f$ Lead-lag 2 output
        v7,  ///< \f$v_7\f$ Stabilizer signal before the limits
        vss, ///< \f$V_{\mathrm{ss}}\f$ Limited stabilizer signal [p.u.]
      };

      /// IEEE power system stabilizer
      template <typename RealT>
      struct Ieeest
      {
        using Parameters        = IeeestParameters;
        using Inputs            = IeeestInputs;
        using InternalVariables = IeeestInternalVariables;

        RealT A1{ZERO<RealT>};
        RealT A2{ZERO<RealT>};
        RealT A3{ZERO<RealT>};
        RealT A4{ZERO<RealT>};
        RealT A5{ZERO<RealT>};
        RealT A6{ZERO<RealT>};
        RealT T1{ZERO<RealT>};
        RealT T2{ONE<RealT>};
        RealT T3{ZERO<RealT>};
        RealT T4{ONE<RealT>};
        RealT T5{ZERO<RealT>};
        RealT T6{ONE<RealT>};
        RealT Ks{ONE<RealT>};
        RealT Lsmin{-0.1};
        RealT Lsmax{0.1};
        RealT Vcl{ZERO<RealT>};
        RealT Vcu{ZERO<RealT>};
        RealT Tdelay{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::A1, &Ieeest::A1},
                                               Parameter{Parameters::A2, &Ieeest::A2},
                                               Parameter{Parameters::A3, &Ieeest::A3},
                                               Parameter{Parameters::A4, &Ieeest::A4},
                                               Parameter{Parameters::A5, &Ieeest::A5},
                                               Parameter{Parameters::A6, &Ieeest::A6},
                                               Parameter{Parameters::T1, &Ieeest::T1},
                                               Parameter{Parameters::T2, &Ieeest::T2},
                                               Parameter{Parameters::T3, &Ieeest::T3},
                                               Parameter{Parameters::T4, &Ieeest::T4},
                                               Parameter{Parameters::T5, &Ieeest::T5},
                                               Parameter{Parameters::T6, &Ieeest::T6},
                                               Parameter{Parameters::Ks, &Ieeest::Ks},
                                               Parameter{Parameters::Lsmin, &Ieeest::Lsmin},
                                               Parameter{Parameters::Lsmax, &Ieeest::Lsmax},
                                               Parameter{Parameters::Vcl, &Ieeest::Vcl},
                                               Parameter{Parameters::Vcu, &Ieeest::Vcu},
                                               Parameter{Parameters::Tdelay, &Ieeest::Tdelay}};

        RealT a1{ZERO<RealT>}; ///< Coefficients of the notch-filter denominator, whose constant term is one
        RealT a2{ZERO<RealT>};
        RealT a3{ZERO<RealT>};
        RealT a4{ZERO<RealT>};
        RealT use_notch{ZERO<RealT>};     ///< One with a notch filter
        RealT use_4th_order{ZERO<RealT>}; ///< One for each order of the notch filter
        RealT use_3rd_order{ZERO<RealT>};
        RealT use_2nd_order{ZERO<RealT>};
        RealT inv_a4{ZERO<RealT>}; ///< Reciprocal of the leading coefficient of each order, zero for the others
        RealT inv_a3{ZERO<RealT>};
        RealT inv_a2{ZERO<RealT>};
        RealT use_T2{ZERO<RealT>}; ///< One for each block with a denominator time constant
        RealT use_T4{ZERO<RealT>};
        RealT use_T6{ZERO<RealT>};

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in IeeestInternalVariables order
        enum : size_t
        {
          X1  = static_cast<size_t>(InternalVariables::x1),
          X2  = static_cast<size_t>(InternalVariables::x2),
          X3  = static_cast<size_t>(InternalVariables::x3),
          X4  = static_cast<size_t>(InternalVariables::x4),
          X5  = static_cast<size_t>(InternalVariables::x5),
          X6  = static_cast<size_t>(InternalVariables::x6),
          X7  = static_cast<size_t>(InternalVariables::x7),
          V4  = static_cast<size_t>(InternalVariables::v4),
          V5  = static_cast<size_t>(InternalVariables::v5),
          V6  = static_cast<size_t>(InternalVariables::v6),
          V7  = static_cast<size_t>(InternalVariables::v7),
          VSS = static_cast<size_t>(InternalVariables::vss),
        };

        // Indices of the inputs, in IeeestInputs order
        enum : size_t
        {
          U = static_cast<size_t>(Inputs::u),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
