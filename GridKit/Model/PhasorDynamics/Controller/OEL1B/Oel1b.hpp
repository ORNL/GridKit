/**
 * @file Oel1b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL1B limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1bData.hpp>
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
      /// Internal variables of a `Oel1b`.
      enum class Oel1bInternalVariables : size_t
      {
        IPU,  ///< \f$I_\mathrm{pu}\f$ Measured field current
        XT,   ///< \f$x_T\f$ Timer
        RT,   ///< \f$r_T\f$ Timer rate
        VOEL, ///< \f$V_\mathrm{oel}\f$ Ceiling of the field voltage
      };

      /// External signal variables of a `Oel1b`.
      enum class Oel1bExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      /**
       * @brief IEEE OEL1B over-excitation limiter model with inverse-time and instantaneous limits.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel1b : public Component<scalar_type, index_type>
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
        using ModelDataT   = Oel1bData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel1b, Oel1bData>;

      public:
        explicit Oel1b(const ModelDataT& data);
        ~Oel1b();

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

        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT IFDmax_{static_cast<RealT>(1.5)};
        RealT IFDlim_{static_cast<RealT>(1.05)};
        RealT HYST_{ZERO<RealT>};
        RealT KCD_{ONE<RealT>};
        RealT Kramp_{static_cast<RealT>(10.0)};
        RealT IFDrated_{static_cast<RealT>(2.7)};

        /// Derived from the parameters and the initial operating point
        RealT A_{ZERO<RealT>};
        RealT Tlow_{ZERO<RealT>};
        RealT Ttop_{ZERO<RealT>};
        RealT KL_{ZERO<RealT>};
        RealT Tm_{ZERO<RealT>};
        RealT Vopen_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ifd_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
