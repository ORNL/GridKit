/**
 * @file Ggov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GGOV1 turbine-governor model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Ggov1/Ggov1Data.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `Ggov1`
      enum class Ggov1InternalVariables : size_t
      {
        PMEAS,  ///< Measured electrical power on component base
        XD,     ///< Governor derivative state
        XI,     ///< Governor integral state
        XACT,   ///< Valve stroke
        XTURB,  ///< Turbine lead-lag state
        XTEMP,  ///< Temperature detection lead-lag state
        XLOAD,  ///< Load limiter lag state
        XLDINT, ///< Load limiter integral state
        XMW,    ///< Supervisory load control state
        XACC,   ///< Acceleration limiter speed lag state
        XFSR,   ///< Fuel command after the acceleration limiter
        EG,     ///< Limited governor error
        FSRN,   ///< Governor fuel request
        FSRT,   ///< Load limiter fuel request
        FSRD,   ///< Limited lesser of the governor and load limiter requests
        FSR,    ///< Fuel command
        PMECH,  ///< Mechanical power on system base
      };

      /// External variables of a `Ggov1`
      enum class Ggov1ExternalVariables : size_t
      {
        OMEGA,  ///< Machine speed deviation
        PELEC,  ///< Electrical power on system base
        PREF,   ///< Load reference on system base
        PAUX,   ///< Auxiliary power on system base
        PMWSET, ///< Supervisory power reference on system base
      };

      /// Parameters and equations of the GGOV1 turbine governor.
      template <typename real_type>
      class Ggov1
      {
        using RealT = real_type;

      public:
        static constexpr auto PMEAS  = static_cast<size_t>(Ggov1InternalVariables::PMEAS);
        static constexpr auto XD     = static_cast<size_t>(Ggov1InternalVariables::XD);
        static constexpr auto XI     = static_cast<size_t>(Ggov1InternalVariables::XI);
        static constexpr auto XACT   = static_cast<size_t>(Ggov1InternalVariables::XACT);
        static constexpr auto XTURB  = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        static constexpr auto XTEMP  = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        static constexpr auto XLOAD  = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        static constexpr auto XLDINT = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        static constexpr auto XMW    = static_cast<size_t>(Ggov1InternalVariables::XMW);
        static constexpr auto XACC   = static_cast<size_t>(Ggov1InternalVariables::XACC);
        static constexpr auto XFSR   = static_cast<size_t>(Ggov1InternalVariables::XFSR);
        static constexpr auto EG     = static_cast<size_t>(Ggov1InternalVariables::EG);
        static constexpr auto FSRN   = static_cast<size_t>(Ggov1InternalVariables::FSRN);
        static constexpr auto FSRT   = static_cast<size_t>(Ggov1InternalVariables::FSRT);
        static constexpr auto FSRD   = static_cast<size_t>(Ggov1InternalVariables::FSRD);
        static constexpr auto FSR    = static_cast<size_t>(Ggov1InternalVariables::FSR);
        static constexpr auto PMECH  = static_cast<size_t>(Ggov1InternalVariables::PMECH);

        static constexpr auto OMEGA  = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);
        static constexpr auto PELEC  = static_cast<size_t>(Ggov1ExternalVariables::PELEC);
        static constexpr auto PREF   = static_cast<size_t>(Ggov1ExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(Ggov1ExternalVariables::PAUX);
        static constexpr auto PMWSET = static_cast<size_t>(Ggov1ExternalVariables::PMWSET);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Ggov1(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        void setDerivedParameters();

        RealT Trate_{0.0};
        RealT Rselect_{1.0};
        bool  Flag_{true};
        RealT R_{0.04};
        RealT Tpelec_{1.0};
        RealT Maxerr_{0.05};
        RealT Minerr_{-0.05};
        RealT Kpgov_{10.0};
        RealT Kigov_{2.0};
        RealT Kdgov_{0.0};
        RealT Tdgov_{1.0};
        RealT Vmax_{1.0};
        RealT Vmin_{0.15};
        RealT Tact_{0.5};
        RealT Kturb_{1.5};
        RealT Wfnl_{0.2};
        RealT Tb_{0.1};
        RealT Tc_{0.0};
        RealT Teng_{0.0};
        RealT Tfload_{3.0};
        RealT Kpload_{2.0};
        RealT Kiload_{0.67};
        RealT Ldref_{1.0};
        RealT Dm_{0.0};
        RealT Ropen_{0.1};
        RealT Rclose_{-0.1};
        RealT Kimw_{0.0};
        RealT Aset_{0.01};
        RealT Ka_{10.0};
        RealT Ta_{0.1};
        RealT Db_{0.0};
        RealT Tsa_{4.0};
        RealT Tsb_{5.0};

        RealT pe_on_{0.0};       ///< One if the droop feeds back the electrical power
        RealT valve_on_{0.0};    ///< One if it feeds back the valve stroke
        RealT fuel_on_{0.0};     ///< One if it feeds back the fuel command
        RealT pmeas_on_{0.0};    ///< One if the droop or the supervisory control reads the measured power
        RealT speed_on_{0.0};    ///< One if the fuel flow is proportional to speed
        RealT acc_on_{0.0};      ///< One with the acceleration limiter
        RealT gov_int_on_{0.0};  ///< One without `Kpgov`, where the governor integrates its error
        RealT load_int_on_{0.0}; ///< One without `Kpload`, where the load limiter integrates its error
        RealT gov_track_{0.0};   ///< Rate at which the governor integral tracks the fuel command [1/s]
        RealT load_track_{0.0};  ///< Rate at which the load limiter integral tracks it [1/s]
        RealT dm_exhaust_{0.0};  ///< Speed exponent of the exhaust temperature
        RealT dm_turbine_{0.0};  ///< Speed damping of the mechanical power

        static constexpr RealT ELECTRICAL_DROOP{1.0};      ///< `Rselect` that feeds back the electrical power
        static constexpr RealT VALVE_DROOP{-1.0};          ///< `Rselect` that feeds back the valve stroke
        static constexpr RealT FUEL_DROOP{-2.0};           ///< `Rselect` that feeds back the fuel command
        static constexpr RealT SUPERVISORY_LIMIT{1.1};     ///< Limit of the supervisory state, per unit of `R`
        static constexpr RealT SPEED_FACTOR_MINIMUM{0.01}; ///< Floor of the speed of the exhaust temperature [p.u.]
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "Ggov1Impl.hpp"
