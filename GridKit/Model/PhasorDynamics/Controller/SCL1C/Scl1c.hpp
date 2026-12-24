/**
 * @file Scl1c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SCL1C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1cData.hpp>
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
      /// Internal variables of a `Scl1c`.
      enum class Scl1cInternalVariables : size_t
      {
        IQ,    ///< \f$I_Q\f$ Filtered reactive current
        IT,    ///< \f$I_T\f$ Filtered stator current (component base)
        ITINV, ///< \f$I_\mathrm{TINV}\f$ Inverse-time stator current (component base)
        XOEX,  ///< \f$x_\mathrm{O}\f$ Overexcited integral state
        XUEX,  ///< \f$x_\mathrm{U}\f$ Underexcited integral state
        QTF,   ///< \f$Q_\mathrm{TF}\f$ Measured reactive power (component base)
        EOEX,  ///< \f$e_\mathrm{O}\f$ Overexcited error
        EUEX,  ///< \f$e_\mathrm{U}\f$ Underexcited error
        VOEX,  ///< \f$V_\mathrm{O}\f$ Overexcited PI controller output
        VUEX,  ///< \f$V_\mathrm{U}\f$ Underexcited PI controller output
        VSCL,  ///< \f$V_\mathrm{scl}\f$ Limiter output
      };

      /// External signal variables of a `Scl1c`.
      enum class Scl1cExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
      };

      /**
       * @brief IEEE SCL1C stator current limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Scl1c : public Component<scalar_type, index_type>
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
        using ModelDataT   = Scl1cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Scl1c, Scl1cData>;

      public:
        explicit Scl1c(const ModelDataT& data);
        ~Scl1c();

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

        /// Raise a current to the exponent K and keep its sign.
        __attribute__((always_inline)) inline ScalarT signedPower(ScalarT u) const;

        /// Smooth anti-windup derivative with a narrow transition.
        static __attribute__((always_inline)) inline ScalarT sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper);

        /// Smooth clamp with a narrow transition.
        static __attribute__((always_inline)) inline ScalarT sharpClamp(ScalarT x, RealT lower, RealT upper);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT ISCLim_{static_cast<RealT>(1.05)};
        RealT TIT_{static_cast<RealT>(0.005)};
        RealT K_{ONE<RealT>};
        RealT TQSL_{ZERO<RealT>};
        RealT IQmin_{static_cast<RealT>(0.02)};
        RealT VSCLdb_{static_cast<RealT>(0.1)};
        RealT TINV_{static_cast<RealT>(10.0)};
        RealT TDSCL_{ZERO<RealT>};
        IdxT  SW1_{1};
        IdxT  SW2_{1};
        RealT KPoex_{static_cast<RealT>(0.1)};
        RealT KIoex_{static_cast<RealT>(0.1)};
        RealT KPuex_{static_cast<RealT>(0.1)};
        RealT KIuex_{static_cast<RealT>(0.1)};
        RealT VSCLmax_{static_cast<RealT>(0.2)};
        RealT VSCLmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT q_on_{ZERO<RealT>};
        RealT inv_on_{ZERO<RealT>};
        RealT Imin_{ZERO<RealT>};
        RealT Tq_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
