/**
 * @file Wt12a1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT12A1 aerodynamic model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1Data.hpp>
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
      /// Internal variables of a `Wt12a1`.
      enum class Wt12a1InternalVariables : size_t
      {
        PF,    ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XI,    ///< \f$x_I\f$ Controller integrator (component base)
        P1,    ///< \f$P_1\f$ First lag output (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
        ERR,   ///< \f$e\f$ Controller error
        PC,    ///< \f$P_\mathrm{c}\f$ Limited controller output (component base)
      };

      /// External signal variables of a `Wt12a1`.
      enum class Wt12a1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Pseudo-governor model of type 1 and type 2 wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt12a1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt12a1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt12a1, Wt12a1Data>;

      public:
        explicit Wt12a1(const ModelDataT& data);
        ~Wt12a1();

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kdroop_{static_cast<RealT>(0.01)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ti_{static_cast<RealT>(0.1)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT Tpe_{static_cast<RealT>(0.1)};
        RealT Pimax_{ONE<RealT>};
        RealT Pimin_{ZERO<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT Kw_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT KI_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT wref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
