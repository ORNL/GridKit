/**
 * @file Ieeeg1pid.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEG1PID governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pidData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Governor
    {
      /// Internal variables of a `Ieeeg1pid`.
      enum class Ieeeg1pidInternalVariables : size_t
      {
        XDR,     ///< \f$x_R\f$ Electrical power droop (component base)
        XI,      ///< \f$x_\mathrm{I}\f$ Controller integrator (component base)
        XD,      ///< \f$x_D\f$ Controller derivative state (component base)
        PV,      ///< \f$P_\mathrm{v}\f$ Valve opening (component base)
        P5,      ///< \f$P_5\f$ Turbine bowl power (component base)
        P6,      ///< \f$P_6\f$ Reheater power (component base)
        P7,      ///< \f$P_7\f$ Crossover power (component base)
        P8,      ///< \f$P_8\f$ Double reheat power (component base)
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External signal variables of a `Ieeeg1pid`.
      enum class Ieeeg1pidExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ High-pressure machine speed deviation
        PELEC,   ///< \f$P_\mathrm{e}^\mathrm{HP}\f$ High-pressure machine electrical power on system base
        PELECLP, ///< \f$P_\mathrm{e}^\mathrm{LP}\f$ Low-pressure machine electrical power on system base
        PREF,    ///< \f$P^\mathrm{ref}\f$ Speed-load reference on system base
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief IEEE type 1 steam turbine-governor model with a PID controller and two shaft outputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeeg1pid : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Ieeeg1pidData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeeg1pid, Ieeeg1pidData>;

      public:
        explicit Ieeeg1pid(const ModelDataT& data);
        ~Ieeeg1pid();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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

        /// Limit the controller integrator while the valve is at its limit.
        __attribute__((always_inline)) inline ScalarT limitIntegral(ScalarT x, ScalarT f, ScalarT valve) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Droop_{static_cast<RealT>(0.05)};
        RealT Tdc_{static_cast<RealT>(0.5)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{ONE<RealT>};
        RealT Kd_{ZERO<RealT>};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT Tcv_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Pthrot_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.3)};
        RealT K2_{ZERO<RealT>};
        RealT Trh_{static_cast<RealT>(8.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT K4_{ZERO<RealT>};
        RealT Tco_{static_cast<RealT>(0.4)};
        RealT K5_{static_cast<RealT>(0.3)};
        RealT K6_{ZERO<RealT>};
        RealT Trhd_{ZERO<RealT>};
        RealT K7_{ZERO<RealT>};
        RealT K8_{ZERO<RealT>};
        RealT Plosshp_{ZERO<RealT>};
        RealT Plosslp_{ZERO<RealT>};
        RealT MBaseH_{static_cast<RealT>(100.0)};
        RealT MBaseL_{static_cast<RealT>(100.0)};
        RealT Dlim_{static_cast<RealT>(0.05)};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT kw_{ZERO<RealT>};
        RealT khp_{ZERO<RealT>};
        RealT klp_{ZERO<RealT>};
        RealT losshp_{ZERO<RealT>};
        RealT losslp_{ZERO<RealT>};
        RealT khinit_{ZERO<RealT>};
        RealT klinit_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT peleclp_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
