/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a steam turbine governor.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Parameter.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Tgov1`
      enum class Tgov1Parameters : size_t
      {
        Trate, ///< \f$T_{\mathrm{rate}}\f$ Turbine rating [MW]
        R,     ///< \f$R\f$ Permanent droop [p.u.]
        Pvmin, ///< \f$P_\mathrm{v}^{\min}\f$ Minimum valve position [p.u.]
        Pvmax, ///< \f$P_\mathrm{v}^{\max}\f$ Maximum valve position [p.u.]
        T1,    ///< \f$T_1\f$ Steam-bowl time constant [s]
        T2,    ///< \f$T_2\f$ Turbine numerator time constant [s]
        T3,    ///< \f$T_3\f$ Reheater time constant [s]
        Dt,    ///< \f$D_\mathrm{t}\f$ Turbine damping coefficient [p.u.]
      };

      /// Inputs of a `Tgov1`, each in per unit
      enum class Tgov1Inputs : size_t
      {
        omega, ///< \f$\omega\f$ Rotor speed deviation
        pref,  ///< \f$P_\mathrm{ref}\f$ Load reference on the turbine rating
      };

      /// Internal variables of a `Tgov1`, each in per unit
      enum class Tgov1InternalVariables : size_t
      {
        ptx, ///< \f$P_\mathrm{t}\f$ Turbine-block output on the turbine rating
        pv,  ///< \f$P_\mathrm{v}\f$ Valve position on the turbine rating
        pm,  ///< \f$P_\mathrm{m}\f$ Mechanical power on the turbine rating
      };

      /// Steam turbine governor on the turbine rating
      template <typename RealT>
      struct Tgov1
      {
        using Parameters        = Tgov1Parameters;
        using Inputs            = Tgov1Inputs;
        using InternalVariables = Tgov1InternalVariables;

        RealT Trate{100.0};
        RealT R{0.05};
        RealT Pvmin{ZERO<RealT>};
        RealT Pvmax{ONE<RealT>};
        RealT T1{0.5};
        RealT T2{2.5};
        RealT T3{7.5};
        RealT Dt{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Trate, &Tgov1::Trate},
                                               Parameter{Parameters::R, &Tgov1::R},
                                               Parameter{Parameters::Pvmin, &Tgov1::Pvmin},
                                               Parameter{Parameters::Pvmax, &Tgov1::Pvmax},
                                               Parameter{Parameters::T1, &Tgov1::T1},
                                               Parameter{Parameters::T2, &Tgov1::T2},
                                               Parameter{Parameters::T3, &Tgov1::T3},
                                               Parameter{Parameters::Dt, &Tgov1::Dt}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `T1` and `T3` [s]

        /// Valve rate on the turbine rating, with speed expressed as a deviation.
        template <typename T>
        [[gnu::always_inline]] static T valveRate(T pv, T pref, T omega, RealT droop, RealT lower, RealT upper, RealT time_constant)
        {
          return Math::antiwindup(pv, -pv + (pref - omega) / droop, lower, upper) / time_constant;
        }

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Tgov1InternalVariables order
        enum : size_t
        {
          PTX = static_cast<size_t>(InternalVariables::ptx),
          PV  = static_cast<size_t>(InternalVariables::pv),
          PM  = static_cast<size_t>(InternalVariables::pm),
        };

        // Indices of the inputs, in Tgov1Inputs order
        enum : size_t
        {
          OMEGA = static_cast<size_t>(Inputs::omega),
          PREF  = static_cast<size_t>(Inputs::pref),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
