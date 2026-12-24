/**
 * @file Stcon.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STCON converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/StconData.hpp>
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
      /// Internal variables of a `Stcon`.
      enum class StconInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Voltage transducer state
        X2,    ///< \f$x_2\f$ Voltage regulator integrator
        UMAX,  ///< \f$U^{\max}\f$ Upper limit of the inverter voltage
        UMIN,  ///< \f$U^{\min}\f$ Lower limit of the inverter voltage
        ISENS, ///< \f$I_s\f$ Filtered current magnitude (component base)
        X6,    ///< \f$x_6\f$ Reactive-power control integrator
        VINT,  ///< \f$V_\mathrm{int}\f$ Inverter voltage
        IQ,    ///< \f$I_q\f$ Reactive current (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Stcon`.
      enum class StconExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
      };

      /**
       * @brief Static synchronous condenser (STATCOM) model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stcon : public Component<scalar_type, index_type>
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
        using ModelDataT   = StconData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stcon, StconData>;

      public:
        explicit Stcon(const ModelDataT& data);
        ~Stcon();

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

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Smooth clamp between moving limits.
        static __attribute__((always_inline)) inline ScalarT clampMoving(ScalarT x, ScalarT lower, ScalarT upper);

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.02)};
        RealT Tf_{static_cast<RealT>(0.01)};
        RealT Kp_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(10.0)};
        RealT Xt_{static_cast<RealT>(0.1)};
        RealT Vmin_{static_cast<RealT>(0.8)};
        RealT Vmax_{static_cast<RealT>(1.2)};
        RealT Kil_{static_cast<RealT>(10.0)};
        RealT Imax_{ONE<RealT>};
        RealT Kqi_{ZERO<RealT>};
        RealT Imxeps_{static_cast<RealT>(0.05)};
        RealT vthresh_{static_cast<RealT>(0.5)};

        /// Derived from the parameters and the initial operating point
        RealT Ptol_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
