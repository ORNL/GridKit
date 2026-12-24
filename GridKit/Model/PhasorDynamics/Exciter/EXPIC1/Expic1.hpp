/**
 * @file Expic1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXPIC1 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1Data.hpp>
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
      /// Internal variables of a `Expic1`.
      enum class Expic1InternalVariables : size_t
      {
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
        ET,   ///< \f$E_T\f$ Sensed terminal voltage
        XA,   ///< \f$x_A\f$ PI regulator integral state
        XR1,  ///< \f$x_\mathrm{R1}\f$ First regulator filter state
        XR2,  ///< \f$x_\mathrm{R2}\f$ Second regulator filter state
        VF1,  ///< \f$V_\mathrm{F1}\f$ First rate feedback state
        XF2,  ///< \f$x_\mathrm{F2}\f$ Second rate feedback state
        EV,   ///< \f$e_V\f$ Voltage error
        VA,   ///< \f$V_A\f$ Limited PI regulator output
        VR,   ///< \f$V_R\f$ Limited regulator output
        SE,   ///< \f$s_E\f$ Exciter saturation contribution
        VSRC, ///< \f$V_\mathrm{src}\f$ Magnitude of the potential and current source
        FEX,  ///< \f$F_\mathrm{ex}\f$ Rectifier loading factor
        VB,   ///< \f$V_B\f$ Rectified source voltage
      };

      /// External signal variables of a `Expic1`.
      enum class Expic1ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      /**
       * @brief Proportional-integral excitation-system model with a compound source.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Expic1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Expic1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Expic1, Expic1Data>;

      public:
        explicit Expic1(const ModelDataT& data);
        ~Expic1();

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

        /// Rectifier loading factor.
        static __attribute__((always_inline)) inline ScalarT rectifier(ScalarT in);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(3.15)};
        RealT Ta1_{ONE<RealT>};
        RealT Vr1_{ONE<RealT>};
        RealT Vr2_{static_cast<RealT>(-0.87)};
        RealT Ta2_{static_cast<RealT>(0.01)};
        RealT Ta3_{ZERO<RealT>};
        RealT Ta4_{ZERO<RealT>};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.87)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf1_{ONE<RealT>};
        RealT Tf2_{static_cast<RealT>(0.1)};
        RealT Efdmax_{static_cast<RealT>(8.0)};
        RealT Efdmin_{static_cast<RealT>(-0.87)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.02)};
        RealT E1_{ZERO<RealT>};
        RealT SE1_{ZERO<RealT>};
        RealT E2_{ZERO<RealT>};
        RealT SE2_{ZERO<RealT>};
        RealT Kp_{static_cast<RealT>(6.5)};
        RealT Ki_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.08)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT src_on_{ZERO<RealT>};
        RealT exc_on_{ZERO<RealT>};
        RealT Tex_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT ifd_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
