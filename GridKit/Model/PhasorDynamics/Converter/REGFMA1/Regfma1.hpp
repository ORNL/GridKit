/**
 * @file Regfma1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGFMA1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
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

    namespace Converter
    {
      /// Internal variables of a `Regfma1`.
      enum class Regfma1InternalVariables : size_t
      {
        DELTA, ///< \f$\delta\f$ Internal voltage angle
        XE,    ///< \f$x_E\f$ Voltage-controller integrator
        PM,    ///< \f$P_M\f$ Filtered active power (component base)
        QM,    ///< \f$Q_M\f$ Filtered reactive power (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XPMAX, ///< \f$x_6\f$ Maximum active-power limiter integrator
        XPMIN, ///< \f$x_7\f$ Minimum active-power limiter integrator
        XQMAX, ///< \f$x_8\f$ Maximum reactive-power limiter integrator
        XQMIN, ///< \f$x_9\f$ Minimum reactive-power limiter integrator
        OMEGA, ///< \f$\omega\f$ Frequency deviation
        E,     ///< \f$E\f$ Internal voltage magnitude
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Regfma1`.
      enum class Regfma1ExternalVariables : size_t
      {
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
      };

      /**
       * @brief Droop-controlled grid-forming inverter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regfma1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::h_;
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
        using ModelDataT   = Regfma1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regfma1, Regfma1Data>;

      public:
        explicit Regfma1(const ModelDataT& data);
        ~Regfma1();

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

        __attribute__((always_inline)) inline int evaluateBusResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth high-value gate.
        RealT inverseMax(RealT value, RealT other, RealT on) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT TPf_{static_cast<RealT>(0.02)};
        RealT TQf_{static_cast<RealT>(0.02)};
        RealT TVf_{static_cast<RealT>(0.02)};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT Imax_{static_cast<RealT>(2.0)};
        RealT Emax_{static_cast<RealT>(1.15)};
        RealT Emin_{ZERO<RealT>};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Qmax_{ONE<RealT>};
        RealT Qmin_{static_cast<RealT>(-1.0)};
        RealT Mp_{static_cast<RealT>(0.01)};
        RealT Mq_{static_cast<RealT>(0.05)};
        RealT Kpv_{ZERO<RealT>};
        RealT Kiv_{static_cast<RealT>(5.86)};
        RealT Kppmax_{static_cast<RealT>(0.01)};
        RealT Kipmax_{static_cast<RealT>(0.1)};
        RealT Kpqmax_{static_cast<RealT>(3.0)};
        RealT Kiqmax_{static_cast<RealT>(20.0)};
        bool  Vflag_{true};
        bool  QVflag_{true};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Kmin_{ZERO<RealT>};
        RealT SP_{ZERO<RealT>};
        RealT SQ_{ZERO<RealT>};
        RealT RP_{ZERO<RealT>};
        RealT RQ_{ZERO<RealT>};
        RealT limit_on_{ZERO<RealT>};
        RealT vpi_on_{ZERO<RealT>};
        RealT qref_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
