/**
 * @file Hrsgsimple.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HRSGSimple governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/HrsgsimpleData.hpp>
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
      /// Internal variables of a `Hrsgsimple`.
      enum class HrsgsimpleInternalVariables : size_t
      {
        XP,    ///< \f$x_P\f$ Turbine power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Hrsgsimple`.
      enum class HrsgsimpleExternalVariables : size_t
      {
        PSOURCE1, ///< \f$P_\mathrm{s}^{(1)}\f$ Mechanical power of source generator 1 on system base
        PSOURCE2, ///< \f$P_\mathrm{s}^{(2)}\f$ Mechanical power of source generator 2 on system base
        PSOURCE3, ///< \f$P_\mathrm{s}^{(3)}\f$ Mechanical power of source generator 3 on system base
        PSOURCE4, ///< \f$P_\mathrm{s}^{(4)}\f$ Mechanical power of source generator 4 on system base
        PSOURCE5, ///< \f$P_\mathrm{s}^{(5)}\f$ Mechanical power of source generator 5 on system base
        PSOURCE6, ///< \f$P_\mathrm{s}^{(6)}\f$ Mechanical power of source generator 6 on system base
      };

      /**
       * @brief Simplified heat recovery steam generator model driven by up to six gas turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hrsgsimple : public Component<scalar_type, index_type>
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
        using ModelDataT   = HrsgsimpleData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hrsgsimple, HrsgsimpleData>;

      public:
        explicit Hrsgsimple(const ModelDataT& data);
        ~Hrsgsimple();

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

        RealT mva_{static_cast<RealT>(100.0)};
        RealT K1_{static_cast<RealT>(0.5)};
        RealT K2_{static_cast<RealT>(0.5)};
        RealT K3_{static_cast<RealT>(0.5)};
        RealT K4_{static_cast<RealT>(0.5)};
        RealT K5_{static_cast<RealT>(0.5)};
        RealT K6_{static_cast<RealT>(0.5)};
        RealT T_{static_cast<RealT>(60.0)};
        RealT Pmax_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT mult_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT psource1_set_{ZERO<RealT>};
        ScalarT psource2_set_{ZERO<RealT>};
        ScalarT psource3_set_{ZERO<RealT>};
        ScalarT psource4_set_{ZERO<RealT>};
        ScalarT psource5_set_{ZERO<RealT>};
        ScalarT psource6_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
