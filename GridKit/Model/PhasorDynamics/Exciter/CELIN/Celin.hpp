/**
 * @file Celin.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CELIN exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/CELIN/CelinData.hpp>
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
      /// Internal variables of a `Celin`.
      enum class CelinInternalVariables : size_t
      {
        E,     ///< \f$E\f$ Normalized field voltage
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XW,    ///< \f$x_W\f$ Filtered active power per terminal voltage
        XB,    ///< \f$x_B\f$ Filtered reactive power per terminal voltage
        XD,    ///< \f$x_D\f$ Derivative state
        XI,    ///< \f$x_{11}\f$ Voltage-regulator integrator output
        XE,    ///< \f$x_E\f$ Exciter supply state
        XMIN,  ///< \f$x_{13}\f$ Minimum field-current limiter integral state
        XMAX,  ///< \f$x_{14}\f$ Maximum field-current limiter integral state
        IEF,   ///< \f$I_\mathrm{ef}\f$ Filtered exciter field current
        UREG,  ///< \f$u_1\f$ Limited voltage-regulator input
        IEREF, ///< \f$I_\mathrm{eref}\f$ Exciter field-current reference
        VR,    ///< \f$V_R\f$ Limited field-current regulator output
        UE,    ///< \f$U_E\f$ Limited exciter supply voltage
        IE,    ///< \f$I_E\f$ Exciter field current
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Celin`.
      enum class CelinExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
      };

      /**
       * @brief ELIN excitation-system model with a field-current regulator and field-current limiters.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Celin : public Component<scalar_type, index_type>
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
        using ModelDataT   = CelinData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Celin, CelinData>;

      public:
        explicit Celin(const ModelDataT& data);
        ~Celin();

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
        static __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT TR1_{static_cast<RealT>(0.01)};
        RealT TR2_{static_cast<RealT>(0.01)};
        RealT TR3_{static_cast<RealT>(0.01)};
        RealT Alpha_{ZERO<RealT>};
        RealT Beta_{ZERO<RealT>};
        RealT TE2_{static_cast<RealT>(0.5)};
        RealT NomEFD_{static_cast<RealT>(2.5)};
        RealT KE2_{ONE<RealT>};
        RealT TR4_{static_cast<RealT>(0.01)};
        RealT K12_{ZERO<RealT>};
        RealT K2_{ZERO<RealT>};
        RealT Psslim_{static_cast<RealT>(0.1)};
        RealT K1_{static_cast<RealT>(20.0)};
        RealT KIEC_{static_cast<RealT>(2.0)};
        RealT KD1_{static_cast<RealT>(0.1)};
        RealT TB1_{static_cast<RealT>(0.05)};
        RealT T11_{static_cast<RealT>(2.0)};
        RealT LIMMAX_PID1_{static_cast<RealT>(2.0)};
        RealT LIMMIN_PID1_{static_cast<RealT>(-1.0)};
        RealT K21_{static_cast<RealT>(10.0)};
        RealT Upmax_{static_cast<RealT>(5.0)};
        RealT Upmin_{static_cast<RealT>(-4.0)};
        RealT K3_{ONE<RealT>};
        RealT T13_{ONE<RealT>};
        RealT K4_{ONE<RealT>};
        RealT T14_{ONE<RealT>};
        RealT KETB_{ONE<RealT>};
        RealT TE_{static_cast<RealT>(0.01)};
        RealT Xp_{ONE<RealT>};
        RealT Iefmax1_{static_cast<RealT>(1.6)};
        RealT Iefmax2_{static_cast<RealT>(1.8)};
        RealT Iefmin_{ZERO<RealT>};
        RealT E1_{ONE<RealT>};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT E2_{static_cast<RealT>(1.4)};
        RealT SE2_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT K11i_{ZERO<RealT>};
        RealT K13i_{ZERO<RealT>};
        RealT K14i_{ZERO<RealT>};
        RealT limit_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
