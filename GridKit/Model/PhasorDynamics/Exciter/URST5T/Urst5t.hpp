/**
 * @file Urst5t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the URST5T exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5tData.hpp>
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

    namespace Exciter
    {
      /// Internal variables of a `Urst5t`.
      enum class Urst5tInternalVariables : size_t
      {
        XE,  ///< \f$x_E\f$ Field-voltage state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        X1,  ///< \f$x_1\f$ First lead-lag state
        X2,  ///< \f$x_2\f$ Second lead-lag state
        ER,  ///< \f$e_R\f$ Gated control error
        VR,  ///< \f$V_R\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Urst5t`.
      enum class Urst5tExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
      };

      /**
       * @brief IEEE proposed ST5B static excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Urst5t : public Component<scalar_type, index_type>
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
        using ModelDataT   = Urst5tData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Urst5t, Urst5tData>;

      public:
        explicit Urst5t(const ModelDataT& data);
        ~Urst5t();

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Tr_{ZERO<RealT>};
        RealT Tc1_{static_cast<RealT>(0.8)};
        RealT Tb1_{static_cast<RealT>(6.0)};
        RealT Tc2_{static_cast<RealT>(0.08)};
        RealT Tb2_{static_cast<RealT>(0.01)};
        RealT Kr_{static_cast<RealT>(200.0)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{static_cast<RealT>(-4.0)};
        RealT T1_{static_cast<RealT>(0.004)};
        RealT Kc_{static_cast<RealT>(0.004)};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ifd_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
