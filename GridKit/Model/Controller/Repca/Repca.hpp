/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCA plant controller model.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Controller/Repca/RepcaData.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Internal variables of a `Repca`
      enum class RepcaInternalVariables : size_t
      {
        VMEAS,  ///< Filtered regulated voltage
        QMEAS,  ///< Filtered reactive-power signal on component base
        XQPI,   ///< Reactive-power PI state on component base
        XQLAG,  ///< Reactive-command lead-lag state on component base
        PMEAS,  ///< Filtered active-power signal on component base
        XPPI,   ///< Active-power PI state on component base
        XPLAG,  ///< Active-power command lag state on component base
        VLDC,   ///< Line-drop compensated voltage magnitude
        VDROOP, ///< Reactive-droop-compensated voltage
        VCTRL,  ///< Selected voltage-measurement input
        SFRZ,   ///< Voltage-enable gate of the reactive-power PI
        ERQ,    ///< Selected reactive-loop error
        ERQDB,  ///< Deadbanded reactive-loop error
        ERQLIM, ///< Limited reactive-loop error
        QPI,    ///< Reactive-power PI output on component base
        QEXT,   ///< Reactive-power command on system base
        EF,     ///< Frequency error after deadband
        EP,     ///< Active-power control error on component base
        EPLIM,  ///< Limited active-power control error on component base
        PPI,    ///< Active-power PI output on component base
        PEXT,   ///< Active-power command on system base
      };

      /// External variables of a `Repca`
      enum class RepcaExternalVariables : size_t
      {
        V,       ///< Regulated-bus voltage magnitude
        P,       ///< Branch active power on system base
        Q,       ///< Branch reactive power on system base
        FREQ,    ///< Frequency
        VREF,    ///< Voltage-control reference
        PREF,    ///< Plant active-power reference on system base
        QREF,    ///< Reactive-power reference on system base
        FREQREF, ///< Frequency reference
      };

      /// Parameters and equations of the REPCA plant controller.
      template <typename real_type>
      class Repca
      {
        using RealT = real_type;

      public:
        static constexpr auto VMEAS  = static_cast<size_t>(RepcaInternalVariables::VMEAS);
        static constexpr auto QMEAS  = static_cast<size_t>(RepcaInternalVariables::QMEAS);
        static constexpr auto XQPI   = static_cast<size_t>(RepcaInternalVariables::XQPI);
        static constexpr auto XQLAG  = static_cast<size_t>(RepcaInternalVariables::XQLAG);
        static constexpr auto PMEAS  = static_cast<size_t>(RepcaInternalVariables::PMEAS);
        static constexpr auto XPPI   = static_cast<size_t>(RepcaInternalVariables::XPPI);
        static constexpr auto XPLAG  = static_cast<size_t>(RepcaInternalVariables::XPLAG);
        static constexpr auto VLDC   = static_cast<size_t>(RepcaInternalVariables::VLDC);
        static constexpr auto VDROOP = static_cast<size_t>(RepcaInternalVariables::VDROOP);
        static constexpr auto VCTRL  = static_cast<size_t>(RepcaInternalVariables::VCTRL);
        static constexpr auto SFRZ   = static_cast<size_t>(RepcaInternalVariables::SFRZ);
        static constexpr auto ERQ    = static_cast<size_t>(RepcaInternalVariables::ERQ);
        static constexpr auto ERQDB  = static_cast<size_t>(RepcaInternalVariables::ERQDB);
        static constexpr auto ERQLIM = static_cast<size_t>(RepcaInternalVariables::ERQLIM);
        static constexpr auto QPI    = static_cast<size_t>(RepcaInternalVariables::QPI);
        static constexpr auto QEXT   = static_cast<size_t>(RepcaInternalVariables::QEXT);
        static constexpr auto EF     = static_cast<size_t>(RepcaInternalVariables::EF);
        static constexpr auto EP     = static_cast<size_t>(RepcaInternalVariables::EP);
        static constexpr auto EPLIM  = static_cast<size_t>(RepcaInternalVariables::EPLIM);
        static constexpr auto PPI    = static_cast<size_t>(RepcaInternalVariables::PPI);
        static constexpr auto PEXT   = static_cast<size_t>(RepcaInternalVariables::PEXT);

        static constexpr auto V       = static_cast<size_t>(RepcaExternalVariables::V);
        static constexpr auto P       = static_cast<size_t>(RepcaExternalVariables::P);
        static constexpr auto Q       = static_cast<size_t>(RepcaExternalVariables::Q);
        static constexpr auto FREQ    = static_cast<size_t>(RepcaExternalVariables::FREQ);
        static constexpr auto VREF    = static_cast<size_t>(RepcaExternalVariables::VREF);
        static constexpr auto PREF    = static_cast<size_t>(RepcaExternalVariables::PREF);
        static constexpr auto QREF    = static_cast<size_t>(RepcaExternalVariables::QREF);
        static constexpr auto FREQREF = static_cast<size_t>(RepcaExternalVariables::FREQREF);

        /// Read model parameters and compute the coefficients of the equations.
        template <ParameterData data_type>
        explicit Repca(const data_type& data);

        /// Check the configured parameters independently of signal connections.
        ConfigurationChecks verify() const;

        int initialize(RealT* y, const RealT* w, RealT qext, RealT pext, RealT va_system_base) const;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const;

      private:
        template <typename value_type>
        [[gnu::always_inline]] inline value_type compensatedVoltage(value_type v, value_type p, value_type q) const;

        void setDerivedParameters();

        RealT mva_{100.0};
        bool  VcompFlag_{true};
        bool  RefFlag_{true};
        bool  Freqflag_{false};
        RealT Tfltr_{0.05};
        RealT Vfrz_{0.7};
        RealT Rc_{0.0};
        RealT Xc_{0.0};
        RealT Kc_{1.0};
        RealT dbdlow_{0.0};
        RealT dbdupper_{0.0};
        RealT emax_{1.0};
        RealT emin_{-1.0};
        RealT Kp_{10.0};
        RealT Ki_{10.0};
        RealT Qmax_{1.0};
        RealT Qmin_{-1.0};
        RealT Tft_{0.0};
        RealT Tfv_{3.0};
        RealT Tp_{0.0};
        RealT fdbd1_{0.0};
        RealT fdbd2_{0.0};
        RealT Ddn_{20.0};
        RealT Dup_{0.0};
        RealT femax_{1.0};
        RealT femin_{-1.0};
        RealT Kpg_{10.0};
        RealT Kig_{10.0};
        RealT Pmax_{2.0};
        RealT Pmin_{0.0};
        RealT Tlag_{3.0};

        RealT vcomp_on_{1.0}; ///< One with line-drop compensation, zero with reactive droop
        RealT vcomp_off_{0.0};
        RealT ref_on_{1.0}; ///< One with voltage control, zero with reactive-power control
        RealT ref_off_{0.0};
        RealT freq_on_{0.0};         ///< One with the active-power command
        RealT q_feedback_gain_{1.0}; ///< Integral gain on the limited output of the reactive-power PI, zero without `Kp`
        RealT q_integral_gain_{0.0}; ///< Integral gain on its error, zero with `Kp`
        RealT p_feedback_gain_{1.0}; ///< Integral gain on the limited output of the active-power PI, zero without `Kpg`
        RealT p_integral_gain_{0.0}; ///< Integral gain on its error, zero with `Kpg`

        static constexpr RealT V_MINIMUM{0.01}; ///< Floor of the regulated voltage that divides the power [p.u.]
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

#include "RepcaImpl.hpp"
