/**
 * @file Reeca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a renewable energy electrical control with voltage-dependent current limits.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Reecb/Reecb.hpp>
#include <GridKit/Model/Parameter.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Reeca`
      enum class ReecaParameters : size_t
      {
        PfFlag, ///< \f$s_\mathrm{pf}\f$ Power-factor control selector
        VFlag,  ///< \f$s_V\f$ Voltage-reference selector of the Volt/VAr control
        QFlag,  ///< \f$s_Q\f$ Reactive-path selector
        Pflag,  ///< \f$s_P\f$ Active-power reference multiplied by the speed
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Current-priority selector
        Trv,    ///< \f$T_\mathrm{rv}\f$ Voltage-measurement filter time constant [s]
        Tp,     ///< \f$T_\mathrm{p}\f$ Electrical-power measurement filter time constant [s]
        Vref0,  ///< \f$V^\mathrm{ref}\f$ Voltage reference of the reactive-current injection [p.u.]
        Vref1,  ///< \f$V^\mathrm{ref}_1\f$ Bias of the voltage command [p.u.]
        Vdip,   ///< \f$V_\mathrm{dip}\f$ Low-voltage threshold for the voltage-band gate [p.u.]
        Vup,    ///< \f$V_\mathrm{up}\f$ High-voltage threshold for the voltage-band gate [p.u.]
        dbd1,   ///< \f$D_1^\mathrm{db}\f$ Lower deadband threshold for voltage-error response [p.u.]
        dbd2,   ///< \f$D_2^\mathrm{db}\f$ Upper deadband threshold for voltage-error response [p.u.]
        kqv,    ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain [p.u.]
        Iql1,   ///< \f$I_{q,\mathrm{inj}}^{\min}\f$ Minimum reactive-current injection [p.u.]
        Iqh1,   ///< \f$I_{q,\mathrm{inj}}^{\max}\f$ Maximum reactive-current injection [p.u.]
        Iqfrz,  ///< \f$I_q^\mathrm{frz}\f$ Reactive-current injection after a dip, unused without `Thld` [p.u.]
        Thld,   ///< \f$T_\mathrm{hld}\f$ Delay of the reactive-current injection after a dip, which is not supported [s]
        Thld2,  ///< \f$T_\mathrm{hld2}\f$ Delay of the active-current limit after a dip, which is not supported [s]
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive-power control output [p.u.]
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive-power control output [p.u.]
        Kqp,    ///< \f$K_\mathrm{qp}\f$ Reactive-power controller proportional gain [p.u.]
        Kqi,    ///< \f$K_\mathrm{qi}\f$ Reactive-power controller integral gain [p.u./s]
        Vmax,   ///< \f$V^{\max}\f$ Maximum voltage-control output [p.u.]
        Vmin,   ///< \f$V^{\min}\f$ Minimum voltage-control output [p.u.]
        Kvp,    ///< \f$K_\mathrm{vp}\f$ Voltage controller proportional gain [p.u.]
        Kvi,    ///< \f$K_\mathrm{vi}\f$ Voltage controller integral gain [p.u./s]
        Tiq,    ///< \f$T_\mathrm{iq}\f$ Reactive-current command lag time constant [s]
        Tpord,  ///< \f$T_\mathrm{pord}\f$ Active-power order filter time constant [s]
        dPmax,  ///< \f$R_P^{\max}\f$ Positive active-power order ramp-rate limit [p.u./s]
        dPmin,  ///< \f$R_P^{\min}\f$ Negative active-power order ramp-rate limit [p.u./s]
        Pmax,   ///< \f$P^{\max}\f$ Maximum active-power order [p.u.]
        Pmin,   ///< \f$P^{\min}\f$ Minimum active-power order [p.u.]
        Imax,   ///< \f$I^{\max}\f$ Maximum converter current [p.u.]
        Vq1,    ///< \f$V_{q,1}\f$ Voltage point 1 of the reactive-current limit [p.u.]
        Iq1,    ///< \f$I_{q,1}\f$ Reactive-current limit point 1 [p.u.]
        Vq2,    ///< \f$V_{q,2}\f$ Voltage point 2 of the reactive-current limit [p.u.]
        Iq2,    ///< \f$I_{q,2}\f$ Reactive-current limit point 2 [p.u.]
        Vq3,    ///< \f$V_{q,3}\f$ Voltage point 3 of the reactive-current limit [p.u.]
        Iq3,    ///< \f$I_{q,3}\f$ Reactive-current limit point 3 [p.u.]
        Vq4,    ///< \f$V_{q,4}\f$ Voltage point 4 of the reactive-current limit [p.u.]
        Iq4,    ///< \f$I_{q,4}\f$ Reactive-current limit point 4 [p.u.]
        Vp1,    ///< \f$V_{p,1}\f$ Voltage point 1 of the active-current limit [p.u.]
        Ip1,    ///< \f$I_{p,1}\f$ Active-current limit point 1 [p.u.]
        Vp2,    ///< \f$V_{p,2}\f$ Voltage point 2 of the active-current limit [p.u.]
        Ip2,    ///< \f$I_{p,2}\f$ Active-current limit point 2 [p.u.]
        Vp3,    ///< \f$V_{p,3}\f$ Voltage point 3 of the active-current limit [p.u.]
        Ip3,    ///< \f$I_{p,3}\f$ Active-current limit point 3 [p.u.]
        Vp4,    ///< \f$V_{p,4}\f$ Voltage point 4 of the active-current limit [p.u.]
        Ip4,    ///< \f$I_{p,4}\f$ Active-current limit point 4 [p.u.]
        mva,    ///< \f$S\f$ Three-phase device rating [MVA]
      };

      /// Inputs of a `Reeca`, each in per unit
      enum class ReecaInputs : size_t
      {
        vt     = static_cast<size_t>(ReecbInputs::vt),     ///< \f$V_t\f$ Terminal voltage
        p      = static_cast<size_t>(ReecbInputs::p),      ///< \f$P\f$ Active power into the network
        q      = static_cast<size_t>(ReecbInputs::q),      ///< \f$Q\f$ Reactive power into the network
        qext   = static_cast<size_t>(ReecbInputs::qext),   ///< \f$Q^\mathrm{ext}\f$ Reactive-power command, or voltage command with `QFlag` and without `VFlag`
        pfaref = static_cast<size_t>(ReecbInputs::pfaref), ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference [rad]
        pref   = static_cast<size_t>(ReecbInputs::pref),   ///< \f$P^\mathrm{ref}\f$ Active-power command
        omega,                                             ///< \f$\omega\f$ Generator speed deviation
      };

      /// Internal variables of a `Reeca`, those of a `Reecb`
      using ReecaInternalVariables = ReecbInternalVariables;

      /// Renewable energy electrical control with voltage-dependent current limits on its rating
      template <typename RealT>
      struct Reeca : Reecb<RealT>
      {
        using ReecbT            = Reecb<RealT>;
        using Parameters        = ReecaParameters;
        using Inputs            = ReecaInputs;
        using InternalVariables = ReecaInternalVariables;

        bool  Pflag{false};
        RealT Vref1{ZERO<RealT>};
        RealT Iqfrz{ZERO<RealT>};
        RealT Thld{ZERO<RealT>};
        RealT Thld2{ZERO<RealT>};
        RealT Vq1{ZERO<RealT>};
        RealT Iq1{ZERO<RealT>};
        RealT Vq2{ZERO<RealT>};
        RealT Iq2{ZERO<RealT>};
        RealT Vq3{ZERO<RealT>};
        RealT Iq3{ZERO<RealT>};
        RealT Vq4{ZERO<RealT>};
        RealT Iq4{ZERO<RealT>};
        RealT Vp1{ZERO<RealT>};
        RealT Ip1{ZERO<RealT>};
        RealT Vp2{ZERO<RealT>};
        RealT Ip2{ZERO<RealT>};
        RealT Vp3{ZERO<RealT>};
        RealT Ip3{ZERO<RealT>};
        RealT Vp4{ZERO<RealT>};
        RealT Ip4{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::PfFlag, &Reeca::PfFlag},
                                               Parameter{Parameters::VFlag, &Reeca::VFlag},
                                               Parameter{Parameters::QFlag, &Reeca::QFlag},
                                               Parameter{Parameters::Pflag, &Reeca::Pflag},
                                               Parameter{Parameters::Pqflag, &Reeca::Pqflag},
                                               Parameter{Parameters::Trv, &Reeca::Trv},
                                               Parameter{Parameters::Tp, &Reeca::Tp},
                                               Parameter{Parameters::Vref0, &Reeca::Vref0},
                                               Parameter{Parameters::Vref1, &Reeca::Vref1},
                                               Parameter{Parameters::Vdip, &Reeca::Vdip},
                                               Parameter{Parameters::Vup, &Reeca::Vup},
                                               Parameter{Parameters::dbd1, &Reeca::dbd1},
                                               Parameter{Parameters::dbd2, &Reeca::dbd2},
                                               Parameter{Parameters::kqv, &Reeca::kqv},
                                               Parameter{Parameters::Iql1, &Reeca::Iql1},
                                               Parameter{Parameters::Iqh1, &Reeca::Iqh1},
                                               Parameter{Parameters::Iqfrz, &Reeca::Iqfrz},
                                               Parameter{Parameters::Thld, &Reeca::Thld},
                                               Parameter{Parameters::Thld2, &Reeca::Thld2},
                                               Parameter{Parameters::Qmax, &Reeca::Qmax},
                                               Parameter{Parameters::Qmin, &Reeca::Qmin},
                                               Parameter{Parameters::Kqp, &Reeca::Kqp},
                                               Parameter{Parameters::Kqi, &Reeca::Kqi},
                                               Parameter{Parameters::Vmax, &Reeca::Vmax},
                                               Parameter{Parameters::Vmin, &Reeca::Vmin},
                                               Parameter{Parameters::Kvp, &Reeca::Kvp},
                                               Parameter{Parameters::Kvi, &Reeca::Kvi},
                                               Parameter{Parameters::Tiq, &Reeca::Tiq},
                                               Parameter{Parameters::Tpord, &Reeca::Tpord},
                                               Parameter{Parameters::dPmax, &Reeca::dPmax},
                                               Parameter{Parameters::dPmin, &Reeca::dPmin},
                                               Parameter{Parameters::Pmax, &Reeca::Pmax},
                                               Parameter{Parameters::Pmin, &Reeca::Pmin},
                                               Parameter{Parameters::Imax, &Reeca::Imax},
                                               Parameter{Parameters::Vq1, &Reeca::Vq1},
                                               Parameter{Parameters::Iq1, &Reeca::Iq1},
                                               Parameter{Parameters::Vq2, &Reeca::Vq2},
                                               Parameter{Parameters::Iq2, &Reeca::Iq2},
                                               Parameter{Parameters::Vq3, &Reeca::Vq3},
                                               Parameter{Parameters::Iq3, &Reeca::Iq3},
                                               Parameter{Parameters::Vq4, &Reeca::Vq4},
                                               Parameter{Parameters::Iq4, &Reeca::Iq4},
                                               Parameter{Parameters::Vp1, &Reeca::Vp1},
                                               Parameter{Parameters::Ip1, &Reeca::Ip1},
                                               Parameter{Parameters::Vp2, &Reeca::Vp2},
                                               Parameter{Parameters::Ip2, &Reeca::Ip2},
                                               Parameter{Parameters::Vp3, &Reeca::Vp3},
                                               Parameter{Parameters::Ip3, &Reeca::Ip3},
                                               Parameter{Parameters::Vp4, &Reeca::Vp4},
                                               Parameter{Parameters::Ip4, &Reeca::Ip4},
                                               Parameter{Parameters::mva, &Reeca::mva}};

        static constexpr size_t CURVE_SEGMENTS{3};

        RealT                             p_speed_on{ZERO<RealT>}; ///< One if the active-power command is multiplied by the speed
        RealT                             vdl1_on{ZERO<RealT>};    ///< One with the reactive-current limit of the voltage
        RealT                             vdl2_on{ZERO<RealT>};    ///< One with the active-current limit of the voltage
        std::array<RealT, CURVE_SEGMENTS> vdl1_slope{};            ///< Slopes of the segments of the reactive-current limit
        std::array<RealT, CURVE_SEGMENTS> vdl2_slope{};            ///< Slopes of the segments of the active-current limit

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Index of the input after those of a `Reecb`, in ReecaInputs order
        enum : size_t
        {
          OMEGA = static_cast<size_t>(Inputs::omega),
        };

        template <typename T>
        [[gnu::always_inline]] static T currentLimit(T v, RealT i1, RealT v1, RealT v2, RealT v3, RealT v4, const std::array<RealT, CURVE_SEGMENTS>& slope);
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
