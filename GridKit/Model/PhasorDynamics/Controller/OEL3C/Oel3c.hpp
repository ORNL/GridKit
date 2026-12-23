/**
 * @file Oel3c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL3C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3cData.hpp>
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
      /// Internal variables of a `Oel3c`.
      enum class Oel3cInternalVariables : size_t
      {
        XTF,   ///< \f$x_\mathrm{TF}\f$ Filtered field signal
        VIOEL, ///< \f$V_\mathrm{IOEL}\f$ Integrator output
        EF,    ///< \f$e_F\f$ Amplified field-signal error
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External signal variables of a `Oel3c`.
      enum class Oel3cExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current signal
      };

      /**
       * @brief IEEE OEL3C summation-point over-excitation limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel3c : public Component<scalar_type, index_type>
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
        using ModelDataT   = Oel3cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel3c, Oel3cData>;

      public:
        explicit Oel3c(const ModelDataT& data);
        ~Oel3c();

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

        /// Raise a signal to the integer exponent K1.
        __attribute__((always_inline)) inline ScalarT powerK1(ScalarT u) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  OELInput_{0};
        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT Kscale_{static_cast<RealT>(0.37)};
        RealT TF_{static_cast<RealT>(0.02)};
        IdxT  K1_{2};
        RealT Koel_{static_cast<RealT>(10.0)};
        RealT Toel_{static_cast<RealT>(30.0)};
        RealT KPoel_{static_cast<RealT>(0.02)};
        RealT VOELmax1_{static_cast<RealT>(10.0)};
        RealT VOELmin1_{static_cast<RealT>(-0.2)};
        RealT VOELmax2_{ZERO<RealT>};
        RealT VOELmin2_{static_cast<RealT>(-0.2)};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};
        RealT efd_on_{ZERO<RealT>};
        RealT vfe_on_{ZERO<RealT>};
        RealT k2_{ZERO<RealT>};
        RealT k3_{ZERO<RealT>};
        RealT k4_{ZERO<RealT>};
        RealT cap_on_{ZERO<RealT>};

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
