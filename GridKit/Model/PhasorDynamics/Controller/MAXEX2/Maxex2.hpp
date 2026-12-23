/**
 * @file Maxex2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MAXEX2 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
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
      /// Internal variables of a `Maxex2`.
      enum class Maxex2InternalVariables : size_t
      {
        VOEL, ///< \f$V_\mathrm{oel}\f$ Limiter output
        XT,   ///< \f$x_T\f$ Timer
      };

      /// External signal variables of a `Maxex2`.
      enum class Maxex2ExternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      /**
       * @brief Over-excitation limiter model with an inverse-time characteristic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Maxex2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Maxex2Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Maxex2, Maxex2Data>;

      public:
        explicit Maxex2(const ModelDataT& data);
        ~Maxex2();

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        bool  EorIField_{false};
        RealT FieldRated_{static_cast<RealT>(3.0)};
        RealT Field1_{static_cast<RealT>(1.1)};
        RealT Time1_{static_cast<RealT>(60.0)};
        RealT Field2_{static_cast<RealT>(1.2)};
        RealT Time2_{static_cast<RealT>(30.0)};
        RealT Field3_{static_cast<RealT>(1.5)};
        RealT Time3_{static_cast<RealT>(15.0)};
        RealT FieldDes_{static_cast<RealT>(1.05)};
        RealT Kmx_{static_cast<RealT>(0.01)};
        RealT Vlow_{static_cast<RealT>(-0.05)};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT efd_set_{ZERO<RealT>};
        ScalarT ifd_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
