/**
 * @file Ggov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a general purpose turbine governor.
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
      /// Parameters of a `Ggov1`
      enum class Ggov1Parameters : size_t
      {
        Trate,   ///< \f$T^\mathrm{rate}\f$ Turbine rating [MW]
        Rselect, ///< Droop feedback: 1 electrical power, -1 valve stroke, -2 fuel command, 0 none
        Flag,    ///< \f$s_\omega\f$ Fuel flow proportional to speed
        R,       ///< \f$R\f$ Permanent droop [p.u.]
        Tpelec,  ///< \f$T_\mathrm{pelec}\f$ Electrical power measurement time constant [s]
        Maxerr,  ///< \f$e^{\max}\f$ Maximum governor error [p.u.]
        Minerr,  ///< \f$e^{\min}\f$ Minimum governor error [p.u.]
        Kpgov,   ///< \f$K_\mathrm{pgov}\f$ Governor proportional gain [p.u.]
        Kigov,   ///< \f$K_\mathrm{igov}\f$ Governor integral gain [p.u./s]
        Kdgov,   ///< \f$K_\mathrm{dgov}\f$ Governor derivative gain [p.u.]
        Tdgov,   ///< \f$T_\mathrm{dgov}\f$ Governor derivative time constant [s]
        Vmax,    ///< \f$V^{\max}\f$ Maximum fuel command [p.u.]
        Vmin,    ///< \f$V^{\min}\f$ Minimum fuel command [p.u.]
        Tact,    ///< \f$T_\mathrm{act}\f$ Actuator time constant [s]
        Kturb,   ///< \f$K_\mathrm{turb}\f$ Turbine gain [p.u.]
        Wfnl,    ///< \f$W_\mathrm{fnl}\f$ No-load fuel flow [p.u.]
        Tb,      ///< \f$T_B\f$ Turbine lag time constant [s]
        Tc,      ///< \f$T_C\f$ Turbine lead time constant [s]
        Teng,    ///< \f$T_\mathrm{eng}\f$ Engine transport delay, which is not supported [s]
        Tfload,  ///< \f$T_\mathrm{fload}\f$ Load limiter time constant [s]
        Kpload,  ///< \f$K_\mathrm{pload}\f$ Load limiter proportional gain [p.u.]
        Kiload,  ///< \f$K_\mathrm{iload}\f$ Load limiter integral gain [p.u./s]
        Ldref,   ///< \f$L_\mathrm{dref}\f$ Load limiter reference [p.u.]
        Dm,      ///< \f$D_\mathrm{m}\f$ Speed sensitivity coefficient [p.u.]
        Ropen,   ///< \f$R_\mathrm{open}\f$ Maximum valve opening rate [p.u./s]
        Rclose,  ///< \f$R_\mathrm{close}\f$ Maximum valve closing rate [p.u./s]
        Kimw,    ///< \f$K_\mathrm{imw}\f$ Supervisory load controller integral gain [p.u./s]
        Aset,    ///< \f$A_\mathrm{set}\f$ Acceleration limiter setpoint [p.u./s]
        Ka,      ///< \f$K_A\f$ Acceleration limiter gain [p.u.]
        Ta,      ///< \f$T_A\f$ Acceleration limiter time constant [s]
        Db,      ///< \f$D_\mathrm{b}\f$ Speed governor deadband [p.u.]
        Tsa,     ///< \f$T_\mathrm{sa}\f$ Temperature detection lead time constant [s]
        Tsb,     ///< \f$T_\mathrm{sb}\f$ Temperature detection lag time constant [s]
      };

      /// Inputs of a `Ggov1`, each in per unit
      enum class Ggov1Inputs : size_t
      {
        omega,  ///< \f$\omega\f$ Rotor speed deviation
        p,      ///< \f$P_\mathrm{elec}\f$ Electrical power on the turbine rating
        pref,   ///< \f$P_\mathrm{ref}\f$ Load reference on the turbine rating
        paux,   ///< \f$P_\mathrm{aux}\f$ Auxiliary reference on the turbine rating
        pmwset, ///< \f$P_\mathrm{mwset}\f$ Supervisory power reference on the turbine rating
      };

      /// Internal variables of a `Ggov1`, each in per unit on the turbine rating
      enum class Ggov1InternalVariables : size_t
      {
        pmeas,  ///< \f$P_\mathrm{elec}^\mathrm{meas}\f$ Measured electrical power
        xd,     ///< \f$x_D\f$ Governor derivative state
        xi,     ///< \f$x_I\f$ Governor integral state
        xact,   ///< \f$x_\mathrm{act}\f$ Valve stroke
        xturb,  ///< \f$x_\mathrm{turb}\f$ Turbine lead-lag state
        xtemp,  ///< \f$x_\mathrm{temp}\f$ Temperature detection lead-lag state
        xload,  ///< \f$x_\mathrm{load}\f$ Load limiter lag state
        xldint, ///< \f$x_\mathrm{ldint}\f$ Load limiter integral state
        xmw,    ///< \f$x_\mathrm{mw}\f$ Supervisory load control state
        xacc,   ///< \f$x_\mathrm{acc}\f$ Acceleration limiter speed lag state
        xfsr,   ///< \f$x_\mathrm{fsr}\f$ Fuel command after the acceleration limiter
        eg,     ///< \f$e_G\f$ Limited governor error
        fsrn,   ///< \f$f_\mathrm{srn}\f$ Governor fuel request
        fsrt,   ///< \f$f_\mathrm{srt}\f$ Load limiter fuel request
        fsrd,   ///< \f$f_\mathrm{srd}\f$ Limited lesser of the governor and load limiter requests
        fsr,    ///< \f$f_\mathrm{sr}\f$ Fuel command
        pmech,  ///< \f$P_\mathrm{m}\f$ Mechanical power
      };

      /// General purpose turbine governor on the turbine rating
      template <typename RealT>
      struct Ggov1
      {
        using Parameters        = Ggov1Parameters;
        using Inputs            = Ggov1Inputs;
        using InternalVariables = Ggov1InternalVariables;

        RealT Trate{ZERO<RealT>};
        int   Rselect{1};
        bool  Flag{true};
        RealT R{0.04};
        RealT Tpelec{ONE<RealT>};
        RealT Maxerr{0.05};
        RealT Minerr{-0.05};
        RealT Kpgov{10.0};
        RealT Kigov{TWO<RealT>};
        RealT Kdgov{ZERO<RealT>};
        RealT Tdgov{ONE<RealT>};
        RealT Vmax{ONE<RealT>};
        RealT Vmin{0.15};
        RealT Tact{HALF<RealT>};
        RealT Kturb{1.5};
        RealT Wfnl{0.2};
        RealT Tb{0.1};
        RealT Tc{ZERO<RealT>};
        RealT Teng{ZERO<RealT>};
        RealT Tfload{THREE<RealT>};
        RealT Kpload{TWO<RealT>};
        RealT Kiload{0.67};
        RealT Ldref{ONE<RealT>};
        RealT Dm{ZERO<RealT>};
        RealT Ropen{0.1};
        RealT Rclose{-0.1};
        RealT Kimw{ZERO<RealT>};
        RealT Aset{0.01};
        RealT Ka{10.0};
        RealT Ta{0.1};
        RealT Db{ZERO<RealT>};
        RealT Tsa{FOUR<RealT>};
        RealT Tsb{5.0};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::Trate, &Ggov1::Trate},
                                               Parameter{Parameters::Rselect, &Ggov1::Rselect},
                                               Parameter{Parameters::Flag, &Ggov1::Flag},
                                               Parameter{Parameters::R, &Ggov1::R},
                                               Parameter{Parameters::Tpelec, &Ggov1::Tpelec},
                                               Parameter{Parameters::Maxerr, &Ggov1::Maxerr},
                                               Parameter{Parameters::Minerr, &Ggov1::Minerr},
                                               Parameter{Parameters::Kpgov, &Ggov1::Kpgov},
                                               Parameter{Parameters::Kigov, &Ggov1::Kigov},
                                               Parameter{Parameters::Kdgov, &Ggov1::Kdgov},
                                               Parameter{Parameters::Tdgov, &Ggov1::Tdgov},
                                               Parameter{Parameters::Vmax, &Ggov1::Vmax},
                                               Parameter{Parameters::Vmin, &Ggov1::Vmin},
                                               Parameter{Parameters::Tact, &Ggov1::Tact},
                                               Parameter{Parameters::Kturb, &Ggov1::Kturb},
                                               Parameter{Parameters::Wfnl, &Ggov1::Wfnl},
                                               Parameter{Parameters::Tb, &Ggov1::Tb},
                                               Parameter{Parameters::Tc, &Ggov1::Tc},
                                               Parameter{Parameters::Teng, &Ggov1::Teng},
                                               Parameter{Parameters::Tfload, &Ggov1::Tfload},
                                               Parameter{Parameters::Kpload, &Ggov1::Kpload},
                                               Parameter{Parameters::Kiload, &Ggov1::Kiload},
                                               Parameter{Parameters::Ldref, &Ggov1::Ldref},
                                               Parameter{Parameters::Dm, &Ggov1::Dm},
                                               Parameter{Parameters::Ropen, &Ggov1::Ropen},
                                               Parameter{Parameters::Rclose, &Ggov1::Rclose},
                                               Parameter{Parameters::Kimw, &Ggov1::Kimw},
                                               Parameter{Parameters::Aset, &Ggov1::Aset},
                                               Parameter{Parameters::Ka, &Ggov1::Ka},
                                               Parameter{Parameters::Ta, &Ggov1::Ta},
                                               Parameter{Parameters::Db, &Ggov1::Db},
                                               Parameter{Parameters::Tsa, &Ggov1::Tsa},
                                               Parameter{Parameters::Tsb, &Ggov1::Tsb}};

        /// Floor of the time constants, and the lag of the fuel command memory [s]
        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3};
        static constexpr int   ELECTRICAL_DROOP{1};        ///< `Rselect` that feeds back the electrical power
        static constexpr int   VALVE_DROOP{-1};            ///< `Rselect` that feeds back the valve stroke
        static constexpr int   FUEL_DROOP{-2};             ///< `Rselect` that feeds back the fuel command
        static constexpr RealT SUPERVISORY_LIMIT{1.1};     ///< Limit of the supervisory state, per unit of `R`
        static constexpr RealT SPEED_FACTOR_MINIMUM{0.01}; ///< Floor of the speed of the exhaust temperature [p.u.]

        RealT pe_on{ZERO<RealT>};       ///< One if the droop feeds back the electrical power
        RealT valve_on{ZERO<RealT>};    ///< One if it feeds back the valve stroke
        RealT fuel_on{ZERO<RealT>};     ///< One if it feeds back the fuel command
        RealT pmeas_on{ZERO<RealT>};    ///< One if the droop or the supervisory control reads the measured power
        RealT speed_on{ZERO<RealT>};    ///< One if the fuel flow is proportional to speed
        RealT acc_on{ZERO<RealT>};      ///< One with the acceleration limiter
        RealT gov_int_on{ZERO<RealT>};  ///< One without `Kpgov`, where the governor integrates its error
        RealT load_int_on{ZERO<RealT>}; ///< One without `Kpload`, where the load limiter integrates its error
        RealT gov_track{ZERO<RealT>};   ///< `Kigov` over `Kpgov`, the rate at which the governor integral tracks the fuel command
        RealT load_track{ZERO<RealT>};  ///< `Kiload` over `Kpload`, the rate at which the load integral tracks it
        RealT dm_exhaust{ZERO<RealT>};  ///< Speed exponent of the exhaust temperature
        RealT dm_turbine{ZERO<RealT>};  ///< Speed damping of the mechanical power

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in Ggov1InternalVariables order
        enum : size_t
        {
          PMEAS  = static_cast<size_t>(InternalVariables::pmeas),
          XD     = static_cast<size_t>(InternalVariables::xd),
          XI     = static_cast<size_t>(InternalVariables::xi),
          XACT   = static_cast<size_t>(InternalVariables::xact),
          XTURB  = static_cast<size_t>(InternalVariables::xturb),
          XTEMP  = static_cast<size_t>(InternalVariables::xtemp),
          XLOAD  = static_cast<size_t>(InternalVariables::xload),
          XLDINT = static_cast<size_t>(InternalVariables::xldint),
          XMW    = static_cast<size_t>(InternalVariables::xmw),
          XACC   = static_cast<size_t>(InternalVariables::xacc),
          XFSR   = static_cast<size_t>(InternalVariables::xfsr),
          EG     = static_cast<size_t>(InternalVariables::eg),
          FSRN   = static_cast<size_t>(InternalVariables::fsrn),
          FSRT   = static_cast<size_t>(InternalVariables::fsrt),
          FSRD   = static_cast<size_t>(InternalVariables::fsrd),
          FSR    = static_cast<size_t>(InternalVariables::fsr),
          PMECH  = static_cast<size_t>(InternalVariables::pmech),
        };

        // Indices of the inputs, in Ggov1Inputs order
        enum : size_t
        {
          OMEGA  = static_cast<size_t>(Inputs::omega),
          P      = static_cast<size_t>(Inputs::p),
          PREF   = static_cast<size_t>(Inputs::pref),
          PAUX   = static_cast<size_t>(Inputs::paux),
          PMWSET = static_cast<size_t>(Inputs::pmwset),
        };
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
