/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Declaration of the TGOV1 turbine-governor model.
 *
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov1`
      enum class Tgov1InternalVariables : size_t
      {
        XTURB, ///< \f$x_{\mathrm{turb}}\f$ Turbine lead-lag state
        PV,    ///< \f$P_v\f$ Valve position
      };

      /// External variables of a `Tgov1`
      enum class Tgov1ExternalVariables : size_t
      {
        DELTAOMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,       ///< \f$P_\mathrm{ref}\f$ Governor reference
      };

      enum class Tgov1CouplingTerms : size_t
      {
        PMECH, ///< \f$P_m\f$ Mechanical-power output
      };

      template <typename scalar_type, typename index_type>
      class Tgov1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::va_system_base_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT          = typename Tgov1Data<RealT, IdxT>::View;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalConnectorT    = SignalConnectorSetT::SignalConnectorT;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;

        static constexpr auto XTURB = static_cast<size_t>(Tgov1InternalVariables::XTURB);
        static constexpr auto PV    = static_cast<size_t>(Tgov1InternalVariables::PV);

        static constexpr auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        static constexpr auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        static constexpr auto PMECH = static_cast<size_t>(Tgov1CouplingTerms::PMECH);

      public:
        static constexpr const auto& manifest = TGOV1_MANIFEST;

        explicit Tgov1(const ModelDataT& data);
        ~Tgov1() = default;

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT) override final;
        void gather() override final;
        int  evaluateResidual() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        // Still to be implemented
        int evaluateJacobian() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

      public:
        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        // Input parameters
        RealT Trate_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Pvmin_{ZERO<RealT>};
        RealT Pvmax_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT T2_{static_cast<RealT>(2.5)};
        RealT T3_{static_cast<RealT>(7.5)};
        RealT Dt_{ZERO<RealT>};

        // Component ports
        SignalPortsT ports_;

        // Parameter initialization function
        void initializeParameters(const ModelDataT& data);
        void setDerivedParams();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        /// Device operating point on system base.
        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
      };

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
