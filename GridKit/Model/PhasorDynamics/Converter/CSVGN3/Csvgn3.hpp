/**
 * @file Csvgn3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CSVGN3 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN3/Csvgn3Data.hpp>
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
      /// Internal variables of a `Csvgn3`.
      enum class Csvgn3InternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ First regulator state
        X2,   ///< \f$x_2\f$ Second regulator state
        X3,   ///< \f$x_3\f$ Thyristor state (component base)
        B,    ///< \f$B\f$ Susceptance (component base)
        VERR, ///< \f$e_V\f$ Voltage error
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Csvgn3`.
      enum class Csvgn3ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
      };

      /**
       * @brief Static shunt compensator model with voltage override.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Csvgn3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Csvgn3Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Csvgn3, Csvgn3Data>;

      public:
        explicit Csvgn3(const ModelDataT& data);
        ~Csvgn3();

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

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K_{static_cast<RealT>(100.0)};
        RealT T1_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(3.0)};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT T5_{static_cast<RealT>(0.03)};
        RealT Rmin_{ZERO<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT CBase_{static_cast<RealT>(50.0)};
        RealT Vov_{static_cast<RealT>(0.2)};

        /// Derived from the parameters and the initial operating point
        RealT Bc_{ZERO<RealT>};
        RealT rmin_{ZERO<RealT>};
        RealT Ptol_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
