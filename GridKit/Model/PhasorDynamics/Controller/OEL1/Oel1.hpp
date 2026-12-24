/**
 * @file Oel1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL1 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1Data.hpp>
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
      /// Internal variables of a `Oel1`.
      enum class Oel1InternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Timer
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Bias of the voltage reference
        VHARD, ///< \f$V_\mathrm{hard}\f$ Hard limit of the field voltage
      };

      /// External signal variables of a `Oel1`.
      enum class Oel1ExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
      };

      /**
       * @brief Over-excitation limiter model with a reference runback and a hard limit.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Oel1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel1, Oel1Data>;

      public:
        explicit Oel1(const ModelDataT& data);
        ~Oel1();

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

        /// Smooth anti-windup derivative with a narrow transition.
        static __attribute__((always_inline)) inline ScalarT sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper);

        RealT voel_{ZERO<RealT>};
        RealT vhard_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        IdxT  Vfdflag_{0};
        RealT Ifdset_{static_cast<RealT>(2.9)};
        RealT Ifdmax_{static_cast<RealT>(3.6)};
        RealT Tpickup_{static_cast<RealT>(5.0)};
        RealT RunBack_{static_cast<RealT>(50.0)};
        RealT Ifcont_{static_cast<RealT>(2.75)};
        IdxT  Alarm_{0};

        /// Derived from the parameters and the initial operating point
        RealT efd_in_{ZERO<RealT>};
        RealT act_on_{ZERO<RealT>};
        RealT GI_{ZERO<RealT>};
        RealT GD_{ZERO<RealT>};
        RealT Treset_{ZERO<RealT>};
        RealT GR_{ZERO<RealT>};
        RealT GF_{ZERO<RealT>};
        RealT cont_on_{ZERO<RealT>};
        RealT Ireset_{ZERO<RealT>};
        RealT Ihard_{ZERO<RealT>};
        RealT Vopen_{ZERO<RealT>};
        RealT Thard_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
