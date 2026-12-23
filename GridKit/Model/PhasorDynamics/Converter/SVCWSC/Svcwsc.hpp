/**
 * @file Svcwsc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SVCWSC converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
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
      /// Internal variables of a `Svcwsc`.
      enum class SvcwscInternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ Voltage transducer state
        X2,   ///< \f$x_2\f$ First regulator state
        X3,   ///< \f$x_3\f$ Second regulator state
        X4,   ///< \f$x_4\f$ Firing control state (component base)
        X5,   ///< \f$x_5\f$ First stabilizer input lag state
        X6,   ///< \f$x_6\f$ First stabilizer lead-lag state
        X7,   ///< \f$x_7\f$ Second stabilizer input lag state
        X8,   ///< \f$x_8\f$ Second stabilizer lead-lag state
        X9,   ///< \f$x_9\f$ Washout state
        VERR, ///< \f$e_V\f$ Voltage error
        VSCS, ///< \f$V_\mathrm{scs}\f$ Stabilizer output
        BR,   ///< \f$B_R\f$ Regulator output (component base)
        BSVS, ///< \f$B_\mathrm{svs}\f$ Controlled susceptance (component base)
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Svcwsc`.
      enum class SvcwscExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ External stabilizer signal
        VSI1, ///< \f$V_\mathrm{SI1}\f$ First stabilizer input
        VSI2, ///< \f$V_\mathrm{SI2}\f$ Second stabilizer input
      };

      /**
       * @brief WSCC static var compensator model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Svcwsc : public Component<scalar_type, index_type>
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
        using ModelDataT   = SvcwscData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Svcwsc, SvcwscData>;

      public:
        explicit Svcwsc(const ModelDataT& data);
        ~Svcwsc();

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

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Ts1_{static_cast<RealT>(0.02)};
        RealT Vemax_{static_cast<RealT>(0.5)};
        RealT Vemin_{static_cast<RealT>(-0.5)};
        RealT Ts2_{ZERO<RealT>};
        RealT Ts3_{static_cast<RealT>(3.55)};
        RealT Ts4_{ZERO<RealT>};
        RealT Ts5_{ZERO<RealT>};
        RealT Ksvs_{static_cast<RealT>(150.0)};
        RealT Ksd_{ZERO<RealT>};
        RealT Bmax_{ONE<RealT>};
        RealT Bpmax_{ONE<RealT>};
        RealT Bpmin_{static_cast<RealT>(-0.5)};
        RealT Bmin_{static_cast<RealT>(-0.5)};
        RealT Ts6_{static_cast<RealT>(0.03)};
        RealT Dv_{ZERO<RealT>};
        RealT V1max_{static_cast<RealT>(0.5)};
        RealT V1min_{static_cast<RealT>(-0.5)};
        RealT V2max_{static_cast<RealT>(0.5)};
        RealT V2min_{static_cast<RealT>(-0.5)};
        RealT Xc_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Bshunt_{ZERO<RealT>};
        RealT Bias_{ZERO<RealT>};
        RealT Ks1_{ZERO<RealT>};
        RealT Ts7_{static_cast<RealT>(0.02)};
        RealT Ts8_{static_cast<RealT>(0.1)};
        RealT Ts9_{static_cast<RealT>(0.1)};
        RealT Ts13_{static_cast<RealT>(5.0)};
        RealT Ts14_{static_cast<RealT>(5.0)};
        RealT Ks3_{ONE<RealT>};
        RealT Vscsmax_{static_cast<RealT>(0.1)};
        RealT Ks2_{ZERO<RealT>};
        RealT Ts10_{static_cast<RealT>(0.02)};
        RealT Ts11_{static_cast<RealT>(0.1)};
        RealT Ts12_{static_cast<RealT>(0.1)};
        IdxT  b_{1};
        RealT V1vcl_{ZERO<RealT>};
        RealT V2vcl_{ZERO<RealT>};
        RealT Tdvcl_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dvhi_{ZERO<RealT>};
        RealT dvlo_{ZERO<RealT>};
        RealT prop_{ZERO<RealT>};
        RealT Ptol_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT vsi1_set_{ZERO<RealT>};
        ScalarT vsi2_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
