/**
 * @file Repcb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCB plant control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/RepcbData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Repcb`.
      enum class RepcbInternalVariables : size_t
      {
        VMEAS, ///< \f$V^\mathrm{meas}\f$ Filtered control voltage
        QMEAS, ///< \f$Q^\mathrm{meas}\f$ Filtered reactive power (component base)
        XPIQ,  ///< \f$x_Q^\mathrm{PI}\f$ Reactive-loop integrator (component base)
        XQLAG, ///< \f$x_Q^\mathrm{lag}\f$ Reactive-command lead-lag state (component base)
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered active power (component base)
        XPIP,  ///< \f$x_P^\mathrm{PI}\f$ Active-loop integrator (component base)
        PLAG,  ///< \f$P^\mathrm{lag}\f$ Active-power command (component base)
        WO1,   ///< \f$Q_{\mathrm{o},1}\f$ Reactive-power command of device 1 (system base)
        WO2,   ///< \f$Q_{\mathrm{o},2}\f$ Reactive-power command of device 2 (system base)
        WO3,   ///< \f$Q_{\mathrm{o},3}\f$ Reactive-power command of device 3 (system base)
        WO4,   ///< \f$Q_{\mathrm{o},4}\f$ Reactive-power command of device 4 (system base)
        WO5,   ///< \f$Q_{\mathrm{o},5}\f$ Reactive-power command of device 5 (system base)
        WO6,   ///< \f$Q_{\mathrm{o},6}\f$ Reactive-power command of device 6 (system base)
        WO7,   ///< \f$Q_{\mathrm{o},7}\f$ Reactive-power command of device 7 (system base)
        WO8,   ///< \f$Q_{\mathrm{o},8}\f$ Reactive-power command of device 8 (system base)
        WO9,   ///< \f$Q_{\mathrm{o},9}\f$ Reactive-power command of device 9 (system base)
        WO10,  ///< \f$Q_{\mathrm{o},10}\f$ Reactive-power command of device 10 (system base)
        PO1,   ///< \f$P_{\mathrm{o},1}\f$ Active-power command of device 1 (system base)
        PO2,   ///< \f$P_{\mathrm{o},2}\f$ Active-power command of device 2 (system base)
        PO3,   ///< \f$P_{\mathrm{o},3}\f$ Active-power command of device 3 (system base)
        PO4,   ///< \f$P_{\mathrm{o},4}\f$ Active-power command of device 4 (system base)
        PO5,   ///< \f$P_{\mathrm{o},5}\f$ Active-power command of device 5 (system base)
        PO6,   ///< \f$P_{\mathrm{o},6}\f$ Active-power command of device 6 (system base)
        PO7,   ///< \f$P_{\mathrm{o},7}\f$ Active-power command of device 7 (system base)
        PO8,   ///< \f$P_{\mathrm{o},8}\f$ Active-power command of device 8 (system base)
        PO9,   ///< \f$P_{\mathrm{o},9}\f$ Active-power command of device 9 (system base)
        PO10,  ///< \f$P_{\mathrm{o},10}\f$ Active-power command of device 10 (system base)
        QPI,   ///< \f$Q^\mathrm{PI}\f$ Reactive-loop control output (component base)
        PPI,   ///< \f$P^\mathrm{PI}\f$ Active-loop control output (component base)
        WEXT,  ///< \f$Q^\mathrm{ext}\f$ Plant reactive-power command (system base)
        PEXT,  ///< \f$P^\mathrm{ext}\f$ Plant active-power command (system base)
      };

      /// External signal variables of a `Repcb`.
      enum class RepcbExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Branch current, real component on system base
        II,      ///< \f$I_i\f$ Branch current, imaginary component on system base
        PMW,     ///< \f$P\f$ Branch active power on system base
        QMV,     ///< \f$Q\f$ Branch reactive power on system base
        FREQ,    ///< \f$f\f$ Bus frequency
        VAUX,    ///< \f$V^\mathrm{aux}\f$ Auxiliary voltage signal
        QAUX,    ///< \f$Q^\mathrm{aux}\f$ Auxiliary reactive-power signal on system base
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        VREF,    ///< \f$V^\mathrm{ref}\f$ Voltage reference
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF,  ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power reference on system base
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Frequency reference
        WREF1,   ///< \f$Q_{1}^\mathrm{ref}\f$ Reactive-command offset of device 1
        WREF2,   ///< \f$Q_{2}^\mathrm{ref}\f$ Reactive-command offset of device 2
        WREF3,   ///< \f$Q_{3}^\mathrm{ref}\f$ Reactive-command offset of device 3
        WREF4,   ///< \f$Q_{4}^\mathrm{ref}\f$ Reactive-command offset of device 4
        WREF5,   ///< \f$Q_{5}^\mathrm{ref}\f$ Reactive-command offset of device 5
        WREF6,   ///< \f$Q_{6}^\mathrm{ref}\f$ Reactive-command offset of device 6
        WREF7,   ///< \f$Q_{7}^\mathrm{ref}\f$ Reactive-command offset of device 7
        WREF8,   ///< \f$Q_{8}^\mathrm{ref}\f$ Reactive-command offset of device 8
        WREF9,   ///< \f$Q_{9}^\mathrm{ref}\f$ Reactive-command offset of device 9
        WREF10,  ///< \f$Q_{10}^\mathrm{ref}\f$ Reactive-command offset of device 10
        PREF1,   ///< \f$P_{1}^\mathrm{ref}\f$ Active-command offset of device 1
        PREF2,   ///< \f$P_{2}^\mathrm{ref}\f$ Active-command offset of device 2
        PREF3,   ///< \f$P_{3}^\mathrm{ref}\f$ Active-command offset of device 3
        PREF4,   ///< \f$P_{4}^\mathrm{ref}\f$ Active-command offset of device 4
        PREF5,   ///< \f$P_{5}^\mathrm{ref}\f$ Active-command offset of device 5
        PREF6,   ///< \f$P_{6}^\mathrm{ref}\f$ Active-command offset of device 6
        PREF7,   ///< \f$P_{7}^\mathrm{ref}\f$ Active-command offset of device 7
        PREF8,   ///< \f$P_{8}^\mathrm{ref}\f$ Active-command offset of device 8
        PREF9,   ///< \f$P_{9}^\mathrm{ref}\f$ Active-command offset of device 9
        PREF10,  ///< \f$P_{10}^\mathrm{ref}\f$ Active-command offset of device 10
      };

      /**
       * @brief Renewable energy plant control model for several devices.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repcb : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = RepcbData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcb, RepcbData>;

      public:
        explicit Repcb(const ModelDataT& data);
        ~Repcb();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Smooth asymmetric frequency-droop response.
        static __attribute__((always_inline)) inline ScalarT droop(ScalarT error, RealT down, RealT up);

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth offset deadband.
        static RealT inverseDeadband(RealT value, RealT lower, RealT upper);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT MVABase_{static_cast<RealT>(100.0)};
        IdxT  RefFlag_{1};
        bool  VcompFlag_{true};
        bool  Freqflag_{false};
        RealT Tfltr_{static_cast<RealT>(0.05)};
        RealT Kp_{ONE<RealT>};
        RealT Ki_{static_cast<RealT>(0.5)};
        RealT Tft_{ZERO<RealT>};
        RealT Tfv_{static_cast<RealT>(0.1)};
        RealT Vfrz_{static_cast<RealT>(0.7)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.02)};
        RealT emax_{static_cast<RealT>(0.1)};
        RealT emin_{static_cast<RealT>(-0.1)};
        RealT dbd_{ZERO<RealT>};
        RealT Qmax_{static_cast<RealT>(0.436)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Kpg_{static_cast<RealT>(0.1)};
        RealT Kig_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.25)};
        RealT fdbd1_{static_cast<RealT>(-0.0006)};
        RealT fdbd2_{static_cast<RealT>(0.0006)};
        RealT femax_{static_cast<RealT>(99.0)};
        RealT femin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Tlag_{static_cast<RealT>(0.1)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{ZERO<RealT>};
        RealT Kw1_{ONE<RealT>};
        RealT Kz1_{ONE<RealT>};
        RealT Tw1_{static_cast<RealT>(0.05)};
        RealT Kw2_{ZERO<RealT>};
        RealT Kz2_{ZERO<RealT>};
        RealT Tw2_{static_cast<RealT>(0.05)};
        RealT Kw3_{ZERO<RealT>};
        RealT Kz3_{ZERO<RealT>};
        RealT Tw3_{static_cast<RealT>(0.05)};
        RealT Kw4_{ZERO<RealT>};
        RealT Kz4_{ZERO<RealT>};
        RealT Tw4_{static_cast<RealT>(0.05)};
        RealT Kw5_{ZERO<RealT>};
        RealT Kz5_{ZERO<RealT>};
        RealT Tw5_{static_cast<RealT>(0.05)};
        RealT Kw6_{ZERO<RealT>};
        RealT Kz6_{ZERO<RealT>};
        RealT Tw6_{static_cast<RealT>(0.05)};
        RealT Kw7_{ZERO<RealT>};
        RealT Kz7_{ZERO<RealT>};
        RealT Tw7_{static_cast<RealT>(0.05)};
        RealT Kw8_{ZERO<RealT>};
        RealT Kz8_{ZERO<RealT>};
        RealT Tw8_{static_cast<RealT>(0.05)};
        RealT Kw9_{ZERO<RealT>};
        RealT Kz9_{ZERO<RealT>};
        RealT Tw9_{static_cast<RealT>(0.05)};
        RealT Kw10_{ZERO<RealT>};
        RealT Kz10_{ZERO<RealT>};
        RealT Tw10_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT v_on_{ZERO<RealT>};
        RealT q_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT comp_on_{ZERO<RealT>};
        RealT freq_on_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};
        RealT rateq_{ZERO<RealT>};
        RealT intq_{ZERO<RealT>};
        RealT ratep_{ZERO<RealT>};
        RealT intp_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT pmw_set_{ZERO<RealT>};
        ScalarT qmv_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT vaux_set_{ZERO<RealT>};
        ScalarT qaux_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT pfaref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT freqref_set_{ZERO<RealT>};
        ScalarT wref1_set_{ZERO<RealT>};
        ScalarT wref2_set_{ZERO<RealT>};
        ScalarT wref3_set_{ZERO<RealT>};
        ScalarT wref4_set_{ZERO<RealT>};
        ScalarT wref5_set_{ZERO<RealT>};
        ScalarT wref6_set_{ZERO<RealT>};
        ScalarT wref7_set_{ZERO<RealT>};
        ScalarT wref8_set_{ZERO<RealT>};
        ScalarT wref9_set_{ZERO<RealT>};
        ScalarT wref10_set_{ZERO<RealT>};
        ScalarT pref1_set_{ZERO<RealT>};
        ScalarT pref2_set_{ZERO<RealT>};
        ScalarT pref3_set_{ZERO<RealT>};
        ScalarT pref4_set_{ZERO<RealT>};
        ScalarT pref5_set_{ZERO<RealT>};
        ScalarT pref6_set_{ZERO<RealT>};
        ScalarT pref7_set_{ZERO<RealT>};
        ScalarT pref8_set_{ZERO<RealT>};
        ScalarT pref9_set_{ZERO<RealT>};
        ScalarT pref10_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
