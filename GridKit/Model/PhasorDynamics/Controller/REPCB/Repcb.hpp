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
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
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

      /// External variables of a `Repcb`.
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
        VR,
        VI,
      };

      enum class RepcbCouplingTerms : size_t
      {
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
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename RepcbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcb, RepcbData>;

        static constexpr auto VMEAS = static_cast<size_t>(RepcbInternalVariables::VMEAS);
        static constexpr auto QMEAS = static_cast<size_t>(RepcbInternalVariables::QMEAS);
        static constexpr auto XPIQ  = static_cast<size_t>(RepcbInternalVariables::XPIQ);
        static constexpr auto XQLAG = static_cast<size_t>(RepcbInternalVariables::XQLAG);
        static constexpr auto PMEAS = static_cast<size_t>(RepcbInternalVariables::PMEAS);
        static constexpr auto XPIP  = static_cast<size_t>(RepcbInternalVariables::XPIP);
        static constexpr auto PLAG  = static_cast<size_t>(RepcbInternalVariables::PLAG);
        static constexpr auto WO1   = static_cast<size_t>(RepcbInternalVariables::WO1);
        static constexpr auto WO2   = static_cast<size_t>(RepcbInternalVariables::WO2);
        static constexpr auto WO3   = static_cast<size_t>(RepcbInternalVariables::WO3);
        static constexpr auto WO4   = static_cast<size_t>(RepcbInternalVariables::WO4);
        static constexpr auto WO5   = static_cast<size_t>(RepcbInternalVariables::WO5);
        static constexpr auto WO6   = static_cast<size_t>(RepcbInternalVariables::WO6);
        static constexpr auto WO7   = static_cast<size_t>(RepcbInternalVariables::WO7);
        static constexpr auto WO8   = static_cast<size_t>(RepcbInternalVariables::WO8);
        static constexpr auto WO9   = static_cast<size_t>(RepcbInternalVariables::WO9);
        static constexpr auto WO10  = static_cast<size_t>(RepcbInternalVariables::WO10);
        static constexpr auto PO1   = static_cast<size_t>(RepcbInternalVariables::PO1);
        static constexpr auto PO2   = static_cast<size_t>(RepcbInternalVariables::PO2);
        static constexpr auto PO3   = static_cast<size_t>(RepcbInternalVariables::PO3);
        static constexpr auto PO4   = static_cast<size_t>(RepcbInternalVariables::PO4);
        static constexpr auto PO5   = static_cast<size_t>(RepcbInternalVariables::PO5);
        static constexpr auto PO6   = static_cast<size_t>(RepcbInternalVariables::PO6);
        static constexpr auto PO7   = static_cast<size_t>(RepcbInternalVariables::PO7);
        static constexpr auto PO8   = static_cast<size_t>(RepcbInternalVariables::PO8);
        static constexpr auto PO9   = static_cast<size_t>(RepcbInternalVariables::PO9);
        static constexpr auto PO10  = static_cast<size_t>(RepcbInternalVariables::PO10);
        static constexpr auto QPI   = static_cast<size_t>(RepcbInternalVariables::QPI);
        static constexpr auto PPI   = static_cast<size_t>(RepcbInternalVariables::PPI);
        static constexpr auto WEXT  = static_cast<size_t>(RepcbInternalVariables::WEXT);
        static constexpr auto PEXT  = static_cast<size_t>(RepcbInternalVariables::PEXT);

        static constexpr auto IR      = static_cast<size_t>(RepcbExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(RepcbExternalVariables::II);
        static constexpr auto PMW     = static_cast<size_t>(RepcbExternalVariables::PMW);
        static constexpr auto QMV     = static_cast<size_t>(RepcbExternalVariables::QMV);
        static constexpr auto FREQ    = static_cast<size_t>(RepcbExternalVariables::FREQ);
        static constexpr auto VAUX    = static_cast<size_t>(RepcbExternalVariables::VAUX);
        static constexpr auto QAUX    = static_cast<size_t>(RepcbExternalVariables::QAUX);
        static constexpr auto PAUX    = static_cast<size_t>(RepcbExternalVariables::PAUX);
        static constexpr auto VREF    = static_cast<size_t>(RepcbExternalVariables::VREF);
        static constexpr auto QREF    = static_cast<size_t>(RepcbExternalVariables::QREF);
        static constexpr auto PFAREF  = static_cast<size_t>(RepcbExternalVariables::PFAREF);
        static constexpr auto PREF    = static_cast<size_t>(RepcbExternalVariables::PREF);
        static constexpr auto FREQREF = static_cast<size_t>(RepcbExternalVariables::FREQREF);
        static constexpr auto WREF1   = static_cast<size_t>(RepcbExternalVariables::WREF1);
        static constexpr auto WREF2   = static_cast<size_t>(RepcbExternalVariables::WREF2);
        static constexpr auto WREF3   = static_cast<size_t>(RepcbExternalVariables::WREF3);
        static constexpr auto WREF4   = static_cast<size_t>(RepcbExternalVariables::WREF4);
        static constexpr auto WREF5   = static_cast<size_t>(RepcbExternalVariables::WREF5);
        static constexpr auto WREF6   = static_cast<size_t>(RepcbExternalVariables::WREF6);
        static constexpr auto WREF7   = static_cast<size_t>(RepcbExternalVariables::WREF7);
        static constexpr auto WREF8   = static_cast<size_t>(RepcbExternalVariables::WREF8);
        static constexpr auto WREF9   = static_cast<size_t>(RepcbExternalVariables::WREF9);
        static constexpr auto WREF10  = static_cast<size_t>(RepcbExternalVariables::WREF10);
        static constexpr auto PREF1   = static_cast<size_t>(RepcbExternalVariables::PREF1);
        static constexpr auto PREF2   = static_cast<size_t>(RepcbExternalVariables::PREF2);
        static constexpr auto PREF3   = static_cast<size_t>(RepcbExternalVariables::PREF3);
        static constexpr auto PREF4   = static_cast<size_t>(RepcbExternalVariables::PREF4);
        static constexpr auto PREF5   = static_cast<size_t>(RepcbExternalVariables::PREF5);
        static constexpr auto PREF6   = static_cast<size_t>(RepcbExternalVariables::PREF6);
        static constexpr auto PREF7   = static_cast<size_t>(RepcbExternalVariables::PREF7);
        static constexpr auto PREF8   = static_cast<size_t>(RepcbExternalVariables::PREF8);
        static constexpr auto PREF9   = static_cast<size_t>(RepcbExternalVariables::PREF9);
        static constexpr auto PREF10  = static_cast<size_t>(RepcbExternalVariables::PREF10);
        static constexpr auto VR      = static_cast<size_t>(RepcbExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(RepcbExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REPCB_MANIFEST;

        explicit Repcb(const ModelDataT& data);
        ~Repcb() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT wo1_{ZERO<RealT>};
        RealT wo2_{ZERO<RealT>};
        RealT wo3_{ZERO<RealT>};
        RealT wo4_{ZERO<RealT>};
        RealT wo5_{ZERO<RealT>};
        RealT wo6_{ZERO<RealT>};
        RealT wo7_{ZERO<RealT>};
        RealT wo8_{ZERO<RealT>};
        RealT wo9_{ZERO<RealT>};
        RealT wo10_{ZERO<RealT>};
        RealT po1_{ZERO<RealT>};
        RealT po2_{ZERO<RealT>};
        RealT po3_{ZERO<RealT>};
        RealT po4_{ZERO<RealT>};
        RealT po5_{ZERO<RealT>};
        RealT po6_{ZERO<RealT>};
        RealT po7_{ZERO<RealT>};
        RealT po8_{ZERO<RealT>};
        RealT po9_{ZERO<RealT>};
        RealT po10_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT p_{ZERO<RealT>};
        RealT q_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vaux_{ZERO<RealT>};
        RealT qaux_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT freqref_{ZERO<RealT>};
        RealT wref1_{ZERO<RealT>};
        RealT wref2_{ZERO<RealT>};
        RealT wref3_{ZERO<RealT>};
        RealT wref4_{ZERO<RealT>};
        RealT wref5_{ZERO<RealT>};
        RealT wref6_{ZERO<RealT>};
        RealT wref7_{ZERO<RealT>};
        RealT wref8_{ZERO<RealT>};
        RealT wref9_{ZERO<RealT>};
        RealT wref10_{ZERO<RealT>};
        RealT pref1_{ZERO<RealT>};
        RealT pref2_{ZERO<RealT>};
        RealT pref3_{ZERO<RealT>};
        RealT pref4_{ZERO<RealT>};
        RealT pref5_{ZERO<RealT>};
        RealT pref6_{ZERO<RealT>};
        RealT pref7_{ZERO<RealT>};
        RealT pref8_{ZERO<RealT>};
        RealT pref9_{ZERO<RealT>};
        RealT pref10_{ZERO<RealT>};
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

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
