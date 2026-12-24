/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCA phasor-dynamics plant-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalConnector;

    namespace Controller
    {
      /// Internal variables of `Repca`.
      enum class RepcaInternalVariables : size_t
      {
        VMEAS,  ///< \f$V^\mathrm{meas}\f$ Differential filtered regulated voltage [p.u.]
        QMEAS,  ///< \f$Q^\mathrm{meas}\f$ Differential filtered reactive power on component base [p.u.]
        XQPI,   ///< \f$x_Q^\mathrm{PI}\f$ Differential reactive-power PI state on component base [p.u.]
        XQLAG,  ///< \f$x_Q^\mathrm{lag}\f$ Differential reactive-command lead-lag state on component base [p.u.]
        PMEAS,  ///< \f$P^\mathrm{meas}\f$ Differential filtered active power on component base [p.u.]
        XPPI,   ///< \f$x_P^\mathrm{PI}\f$ Differential active-power PI state on component base [p.u.]
        PREF,   ///< \f$P^\mathrm{ref}\f$ Differential active-power command lag state on component base [p.u.]
        V,      ///< \f$V\f$ Algebraic regulated-bus voltage magnitude [p.u.]
        VLDC,   ///< \f$V^\mathrm{ldc}\f$ Algebraic line-drop compensated voltage magnitude [p.u.]
        VDROOP, ///< \f$V^\mathrm{droop}\f$ Algebraic reactive-droop-compensated voltage [p.u.]
        VCTRL,  ///< \f$V^\mathrm{ctrl}\f$ Algebraic selected voltage-measurement input [p.u.]
        SFRZ,   ///< \f$s_\mathrm{frz}\f$ Algebraic reactive-power PI voltage-enable gate [-]
        ERQ,    ///< \f$e_\mathrm{RQ}\f$ Algebraic selected reactive-loop error [p.u.]
        ERQDB,  ///< \f$e_\mathrm{RQ}^\mathrm{db}\f$ Algebraic deadbanded reactive-loop error [p.u.]
        ERQLIM, ///< \f$e_\mathrm{RQ}^\mathrm{lim}\f$ Algebraic limited reactive-loop error [p.u.]
        QPI,    ///< \f$Q^\mathrm{PI}\f$ Algebraic reactive-power PI output on component base [p.u.]
        EF,     ///< \f$e_f\f$ Algebraic frequency error after deadband [p.u.]
        EP,     ///< \f$e_P\f$ Algebraic active-power control error on component base [p.u.]
        EPLIM,  ///< \f$e_P^\mathrm{lim}\f$ Algebraic limited active-power control error on component base [p.u.]
        PPI,    ///< \f$P^\mathrm{PI}\f$ Algebraic active-power PI output on component base [p.u.]
      };

      /// External variables of `Repca`.
      enum class RepcaExternalVariables : size_t
      {
        IR,      ///< \f$I_\mathrm{r}\f$ Required branch-current real component on system base [p.u.]
        II,      ///< \f$I_\mathrm{i}\f$ Required branch-current imaginary component on system base [p.u.]
        P,       ///< \f$P\f$ Required branch active power on system base [p.u.]
        Q,       ///< \f$Q\f$ Required branch reactive power on system base [p.u.]
        FREQ,    ///< \f$f\f$ Optional absolute frequency input [p.u.]
        VREF,    ///< \f$V^\mathrm{ref}\f$ Optional voltage-control reference [p.u.]
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Optional plant active-power reference on system base [p.u.]
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Optional reactive-power reference on system base [p.u.]
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Optional absolute frequency reference [p.u.]
        VR,      ///< Real bus voltage
        VI,      ///< Imaginary bus voltage
      };

      enum class RepcaCouplingTerms : size_t
      {
        QEXT, ///< \f$Q^\mathrm{ext}\f$ Algebraic reactive-power command on system base [p.u.]
        PEXT, ///< \f$P^\mathrm{ext}\f$ Algebraic active-power command on system base [p.u.]
      };

      /**
       * @class Repca
       * @brief WECC renewable plant controller with reactive-power and
       *        active-power control paths.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repca : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::va_system_base_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using SignalT             = Signals::SignalConnector<ScalarT, IdxT>;
        using ModelDataT          = typename RepcaData<RealT, IdxT>::View;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT            = Model::VariableMonitor<Repca, RepcaData>;

        static constexpr auto VMEAS  = static_cast<size_t>(RepcaInternalVariables::VMEAS);
        static constexpr auto QMEAS  = static_cast<size_t>(RepcaInternalVariables::QMEAS);
        static constexpr auto XQPI   = static_cast<size_t>(RepcaInternalVariables::XQPI);
        static constexpr auto XQLAG  = static_cast<size_t>(RepcaInternalVariables::XQLAG);
        static constexpr auto PMEAS  = static_cast<size_t>(RepcaInternalVariables::PMEAS);
        static constexpr auto XPPI   = static_cast<size_t>(RepcaInternalVariables::XPPI);
        static constexpr auto Y_PREF = static_cast<size_t>(RepcaInternalVariables::PREF);
        static constexpr auto V      = static_cast<size_t>(RepcaInternalVariables::V);
        static constexpr auto VLDC   = static_cast<size_t>(RepcaInternalVariables::VLDC);
        static constexpr auto VDROOP = static_cast<size_t>(RepcaInternalVariables::VDROOP);
        static constexpr auto VCTRL  = static_cast<size_t>(RepcaInternalVariables::VCTRL);
        static constexpr auto SFRZ   = static_cast<size_t>(RepcaInternalVariables::SFRZ);
        static constexpr auto ERQ    = static_cast<size_t>(RepcaInternalVariables::ERQ);
        static constexpr auto ERQDB  = static_cast<size_t>(RepcaInternalVariables::ERQDB);
        static constexpr auto ERQLIM = static_cast<size_t>(RepcaInternalVariables::ERQLIM);
        static constexpr auto QPI    = static_cast<size_t>(RepcaInternalVariables::QPI);
        static constexpr auto EF     = static_cast<size_t>(RepcaInternalVariables::EF);
        static constexpr auto EP     = static_cast<size_t>(RepcaInternalVariables::EP);
        static constexpr auto EPLIM  = static_cast<size_t>(RepcaInternalVariables::EPLIM);
        static constexpr auto PPI    = static_cast<size_t>(RepcaInternalVariables::PPI);

        static constexpr auto IR      = static_cast<size_t>(RepcaExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(RepcaExternalVariables::II);
        static constexpr auto P       = static_cast<size_t>(RepcaExternalVariables::P);
        static constexpr auto Q       = static_cast<size_t>(RepcaExternalVariables::Q);
        static constexpr auto FREQ    = static_cast<size_t>(RepcaExternalVariables::FREQ);
        static constexpr auto VREF    = static_cast<size_t>(RepcaExternalVariables::VREF);
        static constexpr auto W_PREF  = static_cast<size_t>(RepcaExternalVariables::PREF);
        static constexpr auto QREF    = static_cast<size_t>(RepcaExternalVariables::QREF);
        static constexpr auto FREQREF = static_cast<size_t>(RepcaExternalVariables::FREQREF);
        static constexpr auto VR      = static_cast<size_t>(RepcaExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(RepcaExternalVariables::VI);

        static constexpr auto QEXT = static_cast<size_t>(RepcaCouplingTerms::QEXT);
        static constexpr auto PEXT = static_cast<size_t>(RepcaCouplingTerms::PEXT);

      public:
        static constexpr const auto& manifest = REPCA_MANIFEST;

        static constexpr RealT INITIALIZATION_TOLERANCE = static_cast<RealT>(1.0e-12);

        explicit Repca(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~Repca();

        int  setGridKitComponentID(IdxT component_id) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        [[gnu::always_inline]] inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        /// Smooth asymmetric frequency-droop response.
        static __attribute__((always_inline)) inline ScalarT droop(ScalarT error, RealT down, RealT up);

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        bool invertClamp(ScalarT output, RealT lower, RealT upper, ScalarT& input) const;

        static RealT logOneMinusExp(RealT x);

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        static constexpr RealT INITIALIZATION_LIMIT_OFFSET = static_cast<RealT>(0.1);

        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT mva_base_{static_cast<RealT>(100.0)};
        bool  VcompFlag_{true};
        bool  RefFlag_{true};
        bool  Freqflag_{false};
        RealT Tfltr_{static_cast<RealT>(0.05)};
        RealT Vfrz_{static_cast<RealT>(0.7)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Kc_{ONE<RealT>};
        RealT dbdlow_{ZERO<RealT>};
        RealT dbdupper_{ZERO<RealT>};
        RealT emax_{ONE<RealT>};
        RealT emin_{-ONE<RealT>};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{static_cast<RealT>(10.0)};
        RealT Qmax_{ONE<RealT>};
        RealT Qmin_{-ONE<RealT>};
        RealT Tft_{ZERO<RealT>};
        RealT Tfv_{static_cast<RealT>(3.0)};
        RealT Tp_{ZERO<RealT>};
        RealT fdbd1_{ZERO<RealT>};
        RealT fdbd2_{ZERO<RealT>};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{ZERO<RealT>};
        RealT femax_{ONE<RealT>};
        RealT femin_{-ONE<RealT>};
        RealT Kpg_{static_cast<RealT>(10.0)};
        RealT Kig_{static_cast<RealT>(10.0)};
        RealT Pmax_{static_cast<RealT>(2.0)};
        RealT Pmin_{ZERO<RealT>};
        RealT Tlag_{static_cast<RealT>(3.0)};

        RealT vcomp_on_{ONE<RealT>};
        RealT vcomp_off_{ZERO<RealT>};
        RealT ref_on_{ONE<RealT>};
        RealT ref_off_{ZERO<RealT>};
        RealT freq_on_{ZERO<RealT>};

        RealT q_feedback_gain_{ONE<RealT>};
        RealT q_integral_gain_{ZERO<RealT>};
        RealT p_feedback_gain_{ONE<RealT>};
        RealT p_integral_gain_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        /// Device operating point on system base.
        RealT qext_{ZERO<RealT>};
        RealT pext_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT p_{ZERO<RealT>};
        RealT q_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT freqref_{ONE<RealT>};
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
