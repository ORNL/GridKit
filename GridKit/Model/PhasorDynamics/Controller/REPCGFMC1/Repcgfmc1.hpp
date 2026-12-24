/**
 * @file Repcgfmc1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCGFMC1 plant control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1Data.hpp>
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
      /// Internal variables of a `Repcgfmc1`.
      enum class Repcgfmc1InternalVariables : size_t
      {
        VGFM,    ///< \f$V_\mathrm{GFM}^\mathrm{ref}\f$ Voltage reference of the grid-forming branch
        WGFM,    ///< \f$\omega_\mathrm{GFM}^\mathrm{ref}\f$ Frequency reference of the grid-forming branch
        PGFL,    ///< \f$P_\mathrm{GFL}^\mathrm{cmd}\f$ Active-power command of the grid-following branch (system base)
        QGFL,    ///< \f$Q_\mathrm{GFL}^\mathrm{cmd}\f$ Reactive-power command of the grid-following branch (system base)
        XIP,     ///< \f$x_\mathrm{ip}\f$ Active-power integrator (component base)
        XIQ,     ///< \f$x_\mathrm{iq}\f$ Reactive-power integrator (component base)
        XIV,     ///< \f$x_\mathrm{ivc}\f$ Site voltage control integrator (component base)
        XPV,     ///< \f$x_\mathrm{pvc}\f$ Site voltage control proportional path (component base)
        VLOC,    ///< \f$V_\mathrm{lag}\f$ Delayed inverter voltage
        VIM,     ///< \f$V_\mathrm{inv}^\mathrm{meas}\f$ Filtered inverter voltage
        VSITE,   ///< \f$V_\mathrm{site}^\mathrm{meas}\f$ Filtered site voltage
        FMEAS,   ///< \f$f^\mathrm{meas}\f$ Filtered frequency
        PMEAS,   ///< \f$P^\mathrm{meas}\f$ Filtered site active power (component base)
        QMEAS,   ///< \f$Q^\mathrm{meas}\f$ Filtered site reactive power (component base)
        PTARGET, ///< \f$P_\mathrm{target}\f$ Site active-power target (component base)
        QTARGET, ///< \f$Q_\mathrm{target}\f$ Site reactive-power target (component base)
      };

      /// External signal variables of a `Repcgfmc1`.
      enum class Repcgfmc1ExternalVariables : size_t
      {
        PMW,     ///< \f$P\f$ Branch active power on system base
        QMV,     ///< \f$Q\f$ Branch reactive power on system base
        FREQ,    ///< \f$f\f$ Bus frequency
        VINV,    ///< \f$V_\mathrm{inv}\f$ Terminal voltage magnitude of the inverter
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        QAUX,    ///< \f$Q^\mathrm{aux}\f$ Auxiliary reactive-power signal on system base
        VREF,    ///< \f$V_\mathrm{site}^\mathrm{ref}\f$ Site voltage reference
        QREF,    ///< \f$Q_\mathrm{site}^\mathrm{ref}\f$ Site reactive-power reference on system base
        PREF,    ///< \f$P_\mathrm{site}^\mathrm{ref}\f$ Site active-power reference on system base
        FREQREF, ///< \f$f_\mathrm{site}^\mathrm{ref}\f$ Site frequency reference
      };

      /**
       * @brief Plant control model for hybrid grid-forming and grid-following inverters.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repcgfmc1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Repcgfmc1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcgfmc1, Repcgfmc1Data>;

      public:
        explicit Repcgfmc1(const ModelDataT& data);
        ~Repcgfmc1();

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

        bool  VFlag_{true};
        bool  VrefFlag_{true};
        bool  FFRFlag_{false};
        RealT FRmax_{static_cast<RealT>(99.0)};
        RealT FRmin_{static_cast<RealT>(-99.0)};
        RealT Tfrq_{static_cast<RealT>(0.05)};
        RealT Vfth_{static_cast<RealT>(0.5)};
        RealT Frefmax_{static_cast<RealT>(1.05)};
        RealT Frefmin_{static_cast<RealT>(0.95)};
        RealT Tfref_{static_cast<RealT>(0.1)};
        RealT TVmeas_{static_cast<RealT>(0.02)};
        RealT TVlag_{static_cast<RealT>(0.05)};
        RealT Rloss_{ZERO<RealT>};
        RealT Xloss_{ZERO<RealT>};
        RealT Vrefmax_{static_cast<RealT>(1.1)};
        RealT Vrefmin_{static_cast<RealT>(0.9)};
        RealT TVref_{static_cast<RealT>(0.1)};
        RealT dbfL1_{static_cast<RealT>(-0.0006)};
        RealT dbfH1_{static_cast<RealT>(0.0006)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{static_cast<RealT>(20.0)};
        RealT Pfreqmax_{ONE<RealT>};
        RealT Pfreqmin_{static_cast<RealT>(-1.0)};
        RealT Prefmax_{ONE<RealT>};
        RealT Prefmin_{static_cast<RealT>(-1.0)};
        RealT TPmeas_{static_cast<RealT>(0.05)};
        RealT Kip_{static_cast<RealT>(0.5)};
        RealT PerrRmax_{ONE<RealT>};
        RealT PerrRmin_{static_cast<RealT>(-1.0)};
        RealT Perrmax_{static_cast<RealT>(0.2)};
        RealT Perrmin_{static_cast<RealT>(-0.2)};
        RealT TPlag_{static_cast<RealT>(0.05)};
        RealT Qrefmax_{static_cast<RealT>(0.436)};
        RealT Qrefmin_{static_cast<RealT>(-0.436)};
        RealT TQmeas_{static_cast<RealT>(0.05)};
        RealT Kiq_{static_cast<RealT>(0.5)};
        RealT QerrRmax_{ONE<RealT>};
        RealT QerrRmin_{static_cast<RealT>(-1.0)};
        RealT Qerrmax_{static_cast<RealT>(0.2)};
        RealT Qerrmin_{static_cast<RealT>(-0.2)};
        RealT TQlag_{static_cast<RealT>(0.05)};
        RealT Verrmax_{static_cast<RealT>(0.1)};
        RealT Verrmin_{static_cast<RealT>(-0.1)};
        RealT dbVSL1_{ZERO<RealT>};
        RealT dbVSH1_{ZERO<RealT>};
        RealT Kpvc_{ONE<RealT>};
        RealT Kivc_{static_cast<RealT>(0.5)};
        RealT Qvcmax_{static_cast<RealT>(0.436)};
        RealT Qvcmin_{static_cast<RealT>(-0.436)};
        RealT Tvc_{static_cast<RealT>(0.05)};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT v_on_{ZERO<RealT>};
        RealT vref_on_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};
        RealT Rl_{ZERO<RealT>};
        RealT Xl_{ZERO<RealT>};
        RealT DVerr_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pmw_set_{ZERO<RealT>};
        ScalarT qmv_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT vinv_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT qaux_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT freqref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
