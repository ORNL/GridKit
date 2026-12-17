/**
 * @file Reecb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a renewable energy electrical control.
 */

#pragma once

#include <cstddef>
#include <limits>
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
      /// Parameters of a `Reecb`
      enum class ReecbParameters : size_t
      {
        PfFlag, ///< \f$s_\mathrm{pf}\f$ Power-factor control selector
        VFlag,  ///< \f$s_V\f$ Voltage-reference selector of the Volt/VAr control
        QFlag,  ///< \f$s_Q\f$ Reactive-path selector
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Current-priority selector
        Trv,    ///< \f$T_\mathrm{rv}\f$ Voltage-measurement filter time constant [s]
        Tp,     ///< \f$T_\mathrm{p}\f$ Electrical-power measurement filter time constant [s]
        Vref0,  ///< \f$V^\mathrm{ref}\f$ Voltage reference of the reactive-current injection [p.u.]
        Vdip,   ///< \f$V_\mathrm{dip}\f$ Low-voltage threshold for the voltage-band gate [p.u.]
        Vup,    ///< \f$V_\mathrm{up}\f$ High-voltage threshold for the voltage-band gate [p.u.]
        dbd1,   ///< \f$D_1^\mathrm{db}\f$ Lower deadband threshold for voltage-error response [p.u.]
        dbd2,   ///< \f$D_2^\mathrm{db}\f$ Upper deadband threshold for voltage-error response [p.u.]
        kqv,    ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain [p.u.]
        Iql1,   ///< \f$I_{q,\mathrm{inj}}^{\min}\f$ Minimum reactive-current injection [p.u.]
        Iqh1,   ///< \f$I_{q,\mathrm{inj}}^{\max}\f$ Maximum reactive-current injection [p.u.]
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
        mva,    ///< \f$S\f$ Three-phase device rating [MVA]
      };

      /// Inputs of a `Reecb`, each in per unit
      enum class ReecbInputs : size_t
      {
        vt,     ///< \f$V_t\f$ Terminal voltage
        p,      ///< \f$P\f$ Active power into the network
        q,      ///< \f$Q\f$ Reactive power into the network
        qext,   ///< \f$Q^\mathrm{ext}\f$ Reactive-power command, or voltage command with `QFlag` and without `VFlag`
        pfaref, ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference [rad]
        pref,   ///< \f$P^\mathrm{ref}\f$ Active-power command
      };

      /// Internal variables of a `Reecb`, each in per unit on the device rating
      enum class ReecbInternalVariables : size_t
      {
        vmeas,  ///< \f$V^\mathrm{meas}\f$ Filtered terminal voltage
        pmeas,  ///< \f$P^\mathrm{meas}\f$ Filtered electrical power
        xpiq,   ///< \f$x_Q^\mathrm{PI}\f$ Reactive-power PI state
        xpiv,   ///< \f$x_V^\mathrm{PI}\f$ Voltage-control PI state
        qv,     ///< \f$Q_V\f$ Reactive-current command lag state
        pord,   ///< \f$P^\mathrm{ord}\f$ Filtered active-power order
        vsafe,  ///< \f$V_\mathrm{safe}^\mathrm{meas}\f$ Safe measured voltage
        sdip,   ///< \f$s_\mathrm{dip}\f$ Voltage-band gate
        iqv,    ///< \f$I_q^\mathrm{inj}\f$ Reactive-current injection
        qref,   ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference
        eq,     ///< \f$e_Q\f$ Reactive-power error
        vpiq,   ///< \f$V_Q^\mathrm{PI}\f$ Reactive-power PI output
        epiv,   ///< \f$e_V^\mathrm{PI}\f$ Voltage-control error
        rpord,  ///< \f$r_P^\mathrm{ord}\f$ Limited active-power order rate [p.u./s]
        ilcap,  ///< \f$I_L^\mathrm{cap}\f$ Off-axis current capacity
        iqmax,  ///< \f$I_q^{\max}\f$ Reactive-current limit
        ipmax,  ///< \f$I_p^{\max}\f$ Active-current limit
        iqbase, ///< \f$I_q^\mathrm{base}\f$ Voltage-controller current
        iqraw,  ///< \f$I_q^\mathrm{raw}\f$ Reactive-current command before the limit
        iqcmd,  ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command
        ipcmd,  ///< \f$I_p^\mathrm{cmd}\f$ Active-current command
      };

      /// Renewable energy electrical control on its rating
      template <typename RealT>
      struct Reecb
      {
        using Parameters        = ReecbParameters;
        using Inputs            = ReecbInputs;
        using InternalVariables = ReecbInternalVariables;

        bool  PfFlag{false};
        bool  VFlag{false};
        bool  QFlag{false};
        bool  Pqflag{false};
        RealT Trv{0.02};
        RealT Tp{ZERO<RealT>};
        RealT Vref0{ZERO<RealT>};
        RealT Vdip{0.85};
        RealT Vup{1.15};
        RealT dbd1{ZERO<RealT>};
        RealT dbd2{ZERO<RealT>};
        RealT kqv{5.0};
        RealT Iql1{-1.1};
        RealT Iqh1{1.1};
        RealT Qmax{0.436};
        RealT Qmin{-0.436};
        RealT Kqp{ZERO<RealT>};
        RealT Kqi{0.1};
        RealT Vmax{1.1};
        RealT Vmin{0.9};
        RealT Kvp{18.0};
        RealT Kvi{5.0};
        RealT Tiq{0.02};
        RealT Tpord{0.02};
        RealT dPmax{99.0};
        RealT dPmin{-99.0};
        RealT Pmax{ONE<RealT>};
        RealT Pmin{ZERO<RealT>};
        RealT Imax{1.3};
        RealT mva{ZERO<RealT>};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::PfFlag, &Reecb::PfFlag},
                                               Parameter{Parameters::VFlag, &Reecb::VFlag},
                                               Parameter{Parameters::QFlag, &Reecb::QFlag},
                                               Parameter{Parameters::Pqflag, &Reecb::Pqflag},
                                               Parameter{Parameters::Trv, &Reecb::Trv},
                                               Parameter{Parameters::Tp, &Reecb::Tp},
                                               Parameter{Parameters::Vref0, &Reecb::Vref0},
                                               Parameter{Parameters::Vdip, &Reecb::Vdip},
                                               Parameter{Parameters::Vup, &Reecb::Vup},
                                               Parameter{Parameters::dbd1, &Reecb::dbd1},
                                               Parameter{Parameters::dbd2, &Reecb::dbd2},
                                               Parameter{Parameters::kqv, &Reecb::kqv},
                                               Parameter{Parameters::Iql1, &Reecb::Iql1},
                                               Parameter{Parameters::Iqh1, &Reecb::Iqh1},
                                               Parameter{Parameters::Qmax, &Reecb::Qmax},
                                               Parameter{Parameters::Qmin, &Reecb::Qmin},
                                               Parameter{Parameters::Kqp, &Reecb::Kqp},
                                               Parameter{Parameters::Kqi, &Reecb::Kqi},
                                               Parameter{Parameters::Vmax, &Reecb::Vmax},
                                               Parameter{Parameters::Vmin, &Reecb::Vmin},
                                               Parameter{Parameters::Kvp, &Reecb::Kvp},
                                               Parameter{Parameters::Kvi, &Reecb::Kvi},
                                               Parameter{Parameters::Tiq, &Reecb::Tiq},
                                               Parameter{Parameters::Tpord, &Reecb::Tpord},
                                               Parameter{Parameters::dPmax, &Reecb::dPmax},
                                               Parameter{Parameters::dPmin, &Reecb::dPmin},
                                               Parameter{Parameters::Pmax, &Reecb::Pmax},
                                               Parameter{Parameters::Pmin, &Reecb::Pmin},
                                               Parameter{Parameters::Imax, &Reecb::Imax},
                                               Parameter{Parameters::mva, &Reecb::mva}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Trv`, `Tp`, `Tiq` and `Tpord` [s]
        static constexpr RealT VMEAS_MINIMUM{0.01};           ///< Floor of the measured voltage that divides [p.u.]
        /// Width of the knee of the current circle
        static constexpr RealT CURRENT_CIRCLE_KNEE = 100.0 * std::numeric_limits<RealT>::epsilon() / Math::MU<RealT>;

        RealT pf_on{ZERO<RealT>};    ///< One with power-factor control
        RealT pf_off{ZERO<RealT>};   ///< One without it
        RealT q_on{ZERO<RealT>};     ///< One with Volt/VAr control
        RealT q_off{ZERO<RealT>};    ///< One with the reactive-current lag
        RealT q_pi_on{ZERO<RealT>};  ///< One with the cascaded reactive-power PI
        RealT v_ref_on{ZERO<RealT>}; ///< One if input `qext` is a voltage command
        RealT q_ref_on{ZERO<RealT>}; ///< One if it is a reactive-power command
        RealT pq_on{ZERO<RealT>};    ///< One with active-current priority
        RealT pq_off{ZERO<RealT>};   ///< One with reactive-current priority

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in ReecbInternalVariables order
        enum : size_t
        {
          VMEAS  = static_cast<size_t>(InternalVariables::vmeas),
          PMEAS  = static_cast<size_t>(InternalVariables::pmeas),
          XPIQ   = static_cast<size_t>(InternalVariables::xpiq),
          XPIV   = static_cast<size_t>(InternalVariables::xpiv),
          QV     = static_cast<size_t>(InternalVariables::qv),
          PORD   = static_cast<size_t>(InternalVariables::pord),
          VSAFE  = static_cast<size_t>(InternalVariables::vsafe),
          SDIP   = static_cast<size_t>(InternalVariables::sdip),
          IQV    = static_cast<size_t>(InternalVariables::iqv),
          QREF   = static_cast<size_t>(InternalVariables::qref),
          EQ     = static_cast<size_t>(InternalVariables::eq),
          VPIQ   = static_cast<size_t>(InternalVariables::vpiq),
          EPIV   = static_cast<size_t>(InternalVariables::epiv),
          RPORD  = static_cast<size_t>(InternalVariables::rpord),
          ILCAP  = static_cast<size_t>(InternalVariables::ilcap),
          IQMAX  = static_cast<size_t>(InternalVariables::iqmax),
          IPMAX  = static_cast<size_t>(InternalVariables::ipmax),
          IQBASE = static_cast<size_t>(InternalVariables::iqbase),
          IQRAW  = static_cast<size_t>(InternalVariables::iqraw),
          IQCMD  = static_cast<size_t>(InternalVariables::iqcmd),
          IPCMD  = static_cast<size_t>(InternalVariables::ipcmd),
        };

        // Indices of the inputs, in ReecbInputs order
        enum : size_t
        {
          VT_IN  = static_cast<size_t>(Inputs::vt),
          P_IN   = static_cast<size_t>(Inputs::p),
          Q_IN   = static_cast<size_t>(Inputs::q),
          QEXT   = static_cast<size_t>(Inputs::qext),
          PFAREF = static_cast<size_t>(Inputs::pfaref),
          PREF   = static_cast<size_t>(Inputs::pref),
        };

        template <typename T>
        [[gnu::always_inline]] static T aslew(T rate, RealT lower, RealT upper);

        template <typename T>
        [[gnu::always_inline]] static T awband(T state, T rate, T band);

        template <typename T>
        [[gnu::always_inline]] static T sqrtramp(T x);

        template <typename T>
        [[gnu::always_inline]] static T circleSquare(RealT limit, T high);
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
