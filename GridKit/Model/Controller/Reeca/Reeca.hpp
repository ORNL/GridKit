/**
 * @file Reeca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REECA electrical controller model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Reeca/ReecaData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `Reeca`
      enum class ReecaInternalVariables : size_t
      {
        VMEAS,  ///< Filtered terminal voltage
        PMEAS,  ///< Filtered electrical power on component base
        XPIQ,   ///< Reactive-power PI state
        XPIV,   ///< Voltage-control PI state on component base
        QV,     ///< Reactive-current command lag state on component base
        PORD,   ///< Filtered active-power order on component base
        VSAFE,  ///< Safe measured voltage
        SDIP,   ///< Voltage-band gate
        IQV,    ///< Reactive-current injection on component base
        QREF,   ///< Reactive-power reference on component base
        EQ,     ///< Reactive-power error on component base
        VPIQ,   ///< Reactive-power PI output
        EPIV,   ///< Voltage-control error
        RPORD,  ///< Limited active-power order rate on component base
        ILCAP,  ///< Off-axis current capacity on component base
        IQMAX,  ///< Reactive-current limit on component base
        IPMAX,  ///< Active-current limit on component base
        IQBASE, ///< Voltage-controller current on component base
        IQRAW,  ///< Pre-limit reactive-current command on component base
        IQCMD,  ///< Reactive-current command on system base
        IPCMD,  ///< Active-current command on system base
      };

      /// External variables of a `Reeca`
      enum class ReecaExternalVariables : size_t
      {
        VT,     ///< Terminal voltage magnitude
        PE,     ///< Electrical active-power feedback on system base
        QGEN,   ///< Reactive-power feedback on system base
        QEXT,   ///< Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
        PFAREF, ///< Power-factor angle reference
        PREF,   ///< Active-power reference on system base
        OMEGA,  ///< Generator speed deviation
      };

      /// Parameters and equations of the REECA electrical controller.
      template <typename real_type>
      class Reeca
      {
        using RealT = real_type;

      public:
        static constexpr auto VMEAS  = static_cast<size_t>(ReecaInternalVariables::VMEAS);
        static constexpr auto PMEAS  = static_cast<size_t>(ReecaInternalVariables::PMEAS);
        static constexpr auto XPIQ   = static_cast<size_t>(ReecaInternalVariables::XPIQ);
        static constexpr auto XPIV   = static_cast<size_t>(ReecaInternalVariables::XPIV);
        static constexpr auto QV     = static_cast<size_t>(ReecaInternalVariables::QV);
        static constexpr auto PORD   = static_cast<size_t>(ReecaInternalVariables::PORD);
        static constexpr auto VSAFE  = static_cast<size_t>(ReecaInternalVariables::VSAFE);
        static constexpr auto SDIP   = static_cast<size_t>(ReecaInternalVariables::SDIP);
        static constexpr auto IQV    = static_cast<size_t>(ReecaInternalVariables::IQV);
        static constexpr auto QREF   = static_cast<size_t>(ReecaInternalVariables::QREF);
        static constexpr auto EQ     = static_cast<size_t>(ReecaInternalVariables::EQ);
        static constexpr auto VPIQ   = static_cast<size_t>(ReecaInternalVariables::VPIQ);
        static constexpr auto EPIV   = static_cast<size_t>(ReecaInternalVariables::EPIV);
        static constexpr auto RPORD  = static_cast<size_t>(ReecaInternalVariables::RPORD);
        static constexpr auto ILCAP  = static_cast<size_t>(ReecaInternalVariables::ILCAP);
        static constexpr auto IQMAX  = static_cast<size_t>(ReecaInternalVariables::IQMAX);
        static constexpr auto IPMAX  = static_cast<size_t>(ReecaInternalVariables::IPMAX);
        static constexpr auto IQBASE = static_cast<size_t>(ReecaInternalVariables::IQBASE);
        static constexpr auto IQRAW  = static_cast<size_t>(ReecaInternalVariables::IQRAW);
        static constexpr auto IQCMD  = static_cast<size_t>(ReecaInternalVariables::IQCMD);
        static constexpr auto IPCMD  = static_cast<size_t>(ReecaInternalVariables::IPCMD);

        static constexpr auto VT     = static_cast<size_t>(ReecaExternalVariables::VT);
        static constexpr auto PE     = static_cast<size_t>(ReecaExternalVariables::PE);
        static constexpr auto QGEN   = static_cast<size_t>(ReecaExternalVariables::QGEN);
        static constexpr auto QEXT   = static_cast<size_t>(ReecaExternalVariables::QEXT);
        static constexpr auto PFAREF = static_cast<size_t>(ReecaExternalVariables::PFAREF);
        static constexpr auto PREF   = static_cast<size_t>(ReecaExternalVariables::PREF);
        static constexpr auto OMEGA  = static_cast<size_t>(ReecaExternalVariables::OMEGA);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Reeca(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT iqcmd, RealT ipcmd, RealT va_system_base);

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        template <typename value_type>
        [[gnu::always_inline]] inline value_type reactiveLimit(value_type voltage, value_type capacity) const;

        template <typename value_type>
        [[gnu::always_inline]] inline value_type activeLimit(value_type voltage, value_type capacity) const;

        void setDerivedParameters();

        RealT mva_{0.0};
        bool  PfFlag_{false};
        bool  VFlag_{false};
        bool  QFlag_{false};
        bool  Pflag_{false};
        bool  Pqflag_{false};
        RealT Trv_{0.02};
        RealT Tp_{0.0};
        RealT Vref0_{0.0};
        bool  Vref0_given_{false};
        RealT Vref1_{0.0};
        RealT Vdip_{0.85};
        RealT Vup_{1.15};
        RealT dbd1_{0.0};
        RealT dbd2_{0.0};
        RealT kqv_{5.0};
        RealT Iql1_{-1.1};
        RealT Iqh1_{1.1};
        RealT Iqfrz_{0.0};
        RealT Thld_{0.0};
        RealT Thld2_{0.0};
        RealT Qmax_{0.436};
        RealT Qmin_{-0.436};
        RealT Kqp_{0.0};
        RealT Kqi_{0.1};
        RealT Vmax_{1.1};
        RealT Vmin_{0.9};
        RealT Kvp_{18.0};
        RealT Kvi_{5.0};
        RealT Tiq_{0.02};
        RealT Tpord_{0.02};
        RealT dPmax_{99.0};
        RealT dPmin_{-99.0};
        RealT Pmax_{1.0};
        RealT Pmin_{0.0};
        RealT Imax_{1.3};
        RealT Vq1_{0.0};
        RealT Iq1_{0.0};
        RealT Vq2_{0.0};
        RealT Iq2_{0.0};
        RealT Vq3_{0.0};
        RealT Iq3_{0.0};
        RealT Vq4_{0.0};
        RealT Iq4_{0.0};
        RealT Vp1_{0.0};
        RealT Ip1_{0.0};
        RealT Vp2_{0.0};
        RealT Ip2_{0.0};
        RealT Vp3_{0.0};
        RealT Ip3_{0.0};
        RealT Vp4_{0.0};
        RealT Ip4_{0.0};

        RealT pf_on_{0.0}; ///< One with power-factor control, zero with reactive-power control
        RealT pf_off_{1.0};
        RealT q_on_{0.0}; ///< One with voltage control, zero with the reactive-current lag
        RealT q_off_{1.0};
        RealT q_pi_on_{0.0};  ///< One with voltage control from the reactive-power PI
        RealT v_ref_on_{0.0}; ///< One with voltage control from an external voltage reference
        RealT q_ref_on_{1.0}; ///< Zero with an external voltage reference
        RealT pq_on_{0.0};    ///< One with active-current priority, zero with reactive-current priority
        RealT pq_off_{1.0};
        RealT p_speed_on_{0.0}; ///< One if the active-power reference is multiplied by the speed
        RealT vdl1_on_{0.0};    ///< One with the voltage-dependent reactive-current limit
        RealT vdl1_off_{1.0};
        RealT vdl2_on_{0.0}; ///< One with the voltage-dependent active-current limit
        RealT vdl2_off_{1.0};

        static constexpr RealT V_MINIMUM{0.01}; ///< Floor of the measured voltage that divides the power [p.u.]
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "ReecaImpl.hpp"
