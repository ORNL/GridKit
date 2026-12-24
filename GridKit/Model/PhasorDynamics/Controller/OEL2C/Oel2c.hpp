/**
 * @file Oel2c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL2C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL2C/Oel2cData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Oel2c`.
      enum class Oel2cInternalVariables : size_t
      {
        IPU,   ///< \f$I_\mathrm{pu}\f$ Filtered field signal
        TLIM,  ///< \f$T_\mathrm{lim}\f$ Timer level
        IRAMP, ///< \f$I_\mathrm{ref}\f$ Ramped reference
        IREF,  ///< \f$I_\mathrm{ref,f}\f$ Filtered reference
        XI,    ///< \f$x_\mathrm{I}\f$ Integral state
        XD,    ///< \f$x_\mathrm{D}\f$ Derivative state
        X2,    ///< \f$x_\mathrm{L2}\f$ First lead-lag state
        X1,    ///< \f$x_\mathrm{L1}\f$ Second lead-lag state
        VP,    ///< \f$V_\mathrm{PID}\f$ Limited PID controller output
        VL,    ///< \f$V_\mathrm{L2}\f$ Limited output of the first lead-lag
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External signal variables of a `Oel2c`.
      enum class Oel2cExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current signal
      };

      /**
       * @brief IEEE OEL2C over-excitation limiter model with selectable pickup and limiting characteristics.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel2c : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Oel2cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel2c, Oel2cData>;

      public:
        explicit Oel2c(const ModelDataT& data);
        ~Oel2c();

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

        /// Inverse-time measure of a current.
        static __attribute__((always_inline)) inline ScalarT overload(ScalarT ratio, RealT exponent);

        /// Smooth anti-windup derivative with a narrow transition.
        static __attribute__((always_inline)) inline ScalarT sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper);

        /// Smooth clamp with a narrow transition.
        static __attribute__((always_inline)) inline ScalarT sharpClamp(ScalarT x, RealT lower, RealT upper);

        /// Resting state of a limited lag.
        static RealT restingState(RealT input, RealT lag, RealT lower, RealT upper);

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  OELInput_{0};
        RealT TC1oel_{ZERO<RealT>};
        RealT TB1oel_{ZERO<RealT>};
        RealT TC2oel_{ZERO<RealT>};
        RealT Tb2oel_{ZERO<RealT>};
        RealT KPoel_{static_cast<RealT>(0.1)};
        RealT KIoel_{static_cast<RealT>(0.1)};
        RealT KDoel_{ZERO<RealT>};
        RealT TDoel_{static_cast<RealT>(0.1)};
        RealT VOELmax3_{ZERO<RealT>};
        RealT VOELmin3_{static_cast<RealT>(-0.2)};
        RealT VOELmax2_{ZERO<RealT>};
        RealT VOELmin2_{static_cast<RealT>(-0.2)};
        RealT VOELmax1_{ZERO<RealT>};
        RealT VOELmin1_{static_cast<RealT>(-0.2)};
        RealT Ireset_{static_cast<RealT>(100.0)};
        RealT Ten_{ZERO<RealT>};
        RealT Toff_{ZERO<RealT>};
        RealT ITHoff_{ZERO<RealT>};
        RealT Kscale_{static_cast<RealT>(0.37)};
        RealT TRoel_{static_cast<RealT>(0.02)};
        RealT Kact_{ONE<RealT>};
        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT Iinst_{static_cast<RealT>(1.4)};
        RealT Ilim_{ONE<RealT>};
        RealT TAoel_{static_cast<RealT>(0.04)};
        RealT c1_{ONE<RealT>};
        RealT K1_{static_cast<RealT>(-1.0)};
        RealT c2_{static_cast<RealT>(2.0)};
        RealT K2_{ONE<RealT>};
        RealT VINVmax_{static_cast<RealT>(10.0)};
        RealT VINVmin_{static_cast<RealT>(-1.0)};
        RealT Fixedru_{ZERO<RealT>};
        RealT Fixedrd_{ZERO<RealT>};
        RealT TFCL_{static_cast<RealT>(30.0)};
        RealT Tmax_{static_cast<RealT>(33.0)};
        RealT Tmin_{ZERO<RealT>};
        RealT KFB_{ZERO<RealT>};
        RealT Krd_{static_cast<RealT>(-1.0)};
        RealT Kru_{ONE<RealT>};
        RealT KZRU_{static_cast<RealT>(0.99)};
        RealT IFDrated_{static_cast<RealT>(2.7)};
        IdxT  SW1_{0};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};
        RealT efd_on_{ZERO<RealT>};
        RealT vfe_on_{ZERO<RealT>};
        RealT inv_on_{ZERO<RealT>};
        RealT kT_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ifd_set_{ZERO<RealT>};
        ScalarT efd_set_{ZERO<RealT>};
        ScalarT vfe_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
