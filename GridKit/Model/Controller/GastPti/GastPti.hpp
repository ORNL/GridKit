/**
 * @file GastPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a gas turbine governor.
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
      /// Parameters of a `GastPti`
      enum class GastPtiParameters : size_t
      {
        R,     ///< \f$R\f$ Permanent speed droop [p.u.]
        T1,    ///< \f$T_1\f$ Fuel-valve time constant [s]
        T2,    ///< \f$T_2\f$ Fuel-flow time constant [s]
        T3,    ///< \f$T_3\f$ Exhaust-temperature time constant [s]
        At,    ///< \f$A_T\f$ Ambient-temperature load limit [p.u.]
        Kt,    ///< \f$K_T\f$ Exhaust-temperature feedback gain [p.u.]
        Vmax,  ///< \f$V^{\max}\f$ Upper valve response limit [p.u.]
        Vmin,  ///< \f$V^{\min}\f$ Lower valve response limit [p.u.]
        Dturb, ///< \f$D^\mathrm{turb}\f$ Turbine damping coefficient [p.u.]
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine rating [MW]
      };

      /// Inputs of a `GastPti`, each in per unit
      enum class GastPtiInputs : size_t
      {
        omega, ///< \f$\omega\f$ Rotor speed deviation
        pref,  ///< \f$P^\mathrm{ref}\f$ Load reference on the turbine rating
      };

      /// Internal variables of a `GastPti`, each in per unit
      enum class GastPtiInternalVariables : size_t
      {
        xvalve, ///< \f$x_V\f$ Fuel-valve state on the turbine rating
        xflow,  ///< \f$x_F\f$ Fuel-flow state on the turbine rating
        xtemp,  ///< \f$x_T\f$ Exhaust-temperature feedback state on the turbine rating
        vload,  ///< \f$V_D\f$ Speed and load fuel demand on the turbine rating
        vtemp,  ///< \f$V_T\f$ Temperature-limit demand on the turbine rating
        vlv,    ///< \f$V\f$ Smooth low-value selector output on the turbine rating
        pmech,  ///< \f$P_\mathrm{m}\f$ Mechanical power on the turbine rating
      };

      /// Gas turbine governor on the turbine rating
      template <typename RealT>
      struct GastPti
      {
        using Parameters        = GastPtiParameters;
        using Inputs            = GastPtiInputs;
        using InternalVariables = GastPtiInternalVariables;

        RealT R{0.05};
        RealT T1{0.4};
        RealT T2{0.1};
        RealT T3{3.0};
        RealT At{ONE<RealT>};
        RealT Kt{TWO<RealT>};
        RealT Vmax{ONE<RealT>};
        RealT Vmin{ZERO<RealT>};
        RealT Dturb{ZERO<RealT>};
        RealT Trate{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::R, &GastPti::R},
                                               Parameter{Parameters::T1, &GastPti::T1},
                                               Parameter{Parameters::T2, &GastPti::T2},
                                               Parameter{Parameters::T3, &GastPti::T3},
                                               Parameter{Parameters::At, &GastPti::At},
                                               Parameter{Parameters::Kt, &GastPti::Kt},
                                               Parameter{Parameters::Vmax, &GastPti::Vmax},
                                               Parameter{Parameters::Vmin, &GastPti::Vmin},
                                               Parameter{Parameters::Dturb, &GastPti::Dturb},
                                               Parameter{Parameters::Trate, &GastPti::Trate}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `T1`, `T2` and `T3` [s]

        RealT valve_on{ZERO<RealT>}; ///< One unless the valve limits coincide

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in GastPtiInternalVariables order
        enum : size_t
        {
          XVALVE = static_cast<size_t>(InternalVariables::xvalve),
          XFLOW  = static_cast<size_t>(InternalVariables::xflow),
          XTEMP  = static_cast<size_t>(InternalVariables::xtemp),
          VLOAD  = static_cast<size_t>(InternalVariables::vload),
          VTEMP  = static_cast<size_t>(InternalVariables::vtemp),
          VLV    = static_cast<size_t>(InternalVariables::vlv),
          PMECH  = static_cast<size_t>(InternalVariables::pmech),
        };

        // Indices of the inputs, in GastPtiInputs order
        enum : size_t
        {
          OMEGA = static_cast<size_t>(Inputs::omega),
          PREF  = static_cast<size_t>(Inputs::pref),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
