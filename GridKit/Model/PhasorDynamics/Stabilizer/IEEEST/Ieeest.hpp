/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEST Power System Stabilizer.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of `Ieeest`
      enum class IeeestInternalVariables : size_t
      {
        X1, ///< \f$x_1\f$ Notch-filter signal state
        X2, ///< \f$x_2\f$ First derivative of the filtered signal
        X3, ///< \f$x_3\f$ Second derivative of the filtered signal
        X4, ///< \f$x_4\f$ Third derivative of the filtered signal
        X5, ///< \f$x_5\f$ Lead-lag 1 state
        X6, ///< \f$x_6\f$ Lead-lag 2 state
        X7, ///< \f$x_7\f$ Washout state
        V4, ///< \f$v_4\f$ Notch-filter output
        V5, ///< \f$v_5\f$ Lead-lag 1 output
        V6, ///< \f$v_6\f$ Lead-lag 2 output
        V7, ///< \f$v_7\f$ Unlimited stabilizer signal
      };

      /// External variables of an `Ieeest`.
      enum class IeeestExternalVariables : size_t
      {
        U, ///< \f$u\f$ Stabilizer input signal
      };

      enum class IeeestCouplingTerms : size_t
      {
        VSS, ///< \f$V_{\mathrm{ss}}\f$ Limited stabilizer signal and model output
      };

      template <typename scalar_type, typename index_type>
      class Ieeest : public Component<scalar_type, index_type>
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

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT          = typename IeeestData<RealT, IdxT>::View;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT            = Model::VariableMonitor<Ieeest, IeeestData>;

        static constexpr auto X1 = static_cast<size_t>(IeeestInternalVariables::X1);
        static constexpr auto X2 = static_cast<size_t>(IeeestInternalVariables::X2);
        static constexpr auto X3 = static_cast<size_t>(IeeestInternalVariables::X3);
        static constexpr auto X4 = static_cast<size_t>(IeeestInternalVariables::X4);
        static constexpr auto X5 = static_cast<size_t>(IeeestInternalVariables::X5);
        static constexpr auto X6 = static_cast<size_t>(IeeestInternalVariables::X6);
        static constexpr auto X7 = static_cast<size_t>(IeeestInternalVariables::X7);
        static constexpr auto V4 = static_cast<size_t>(IeeestInternalVariables::V4);
        static constexpr auto V5 = static_cast<size_t>(IeeestInternalVariables::V5);
        static constexpr auto V6 = static_cast<size_t>(IeeestInternalVariables::V6);
        static constexpr auto V7 = static_cast<size_t>(IeeestInternalVariables::V7);

        static constexpr auto U = static_cast<size_t>(IeeestExternalVariables::U);

        static constexpr auto VSS = static_cast<size_t>(IeeestCouplingTerms::VSS);

      public:
        static constexpr const auto& manifest = IEEEST_MANIFEST;

        explicit Ieeest(const ModelDataT& data);
        ~Ieeest();

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*,
            const ScalarT*,
            const ScalarT*,
            ScalarT*);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT*,
            const ScalarT*,
            const ScalarT*,
            ScalarT*);

      private:
        RealT A1_{0};
        RealT A2_{0};
        RealT A3_{0};
        RealT A4_{0};
        RealT A5_{0};
        RealT A6_{0};
        RealT T1_{0};
        RealT T2_{1};
        RealT T3_{0};
        RealT T4_{1};
        RealT T5_{0};
        RealT T6_{1};
        RealT Ks_{1};
        RealT Lsmin_{-0.1};
        RealT Lsmax_{0.1};
        RealT Vcl_{0};
        RealT Vcu_{0};
        RealT Tdelay_{0};

        RealT a0_{1};
        RealT a1_{0};
        RealT a2_{0};
        RealT a3_{0};
        RealT a4_{0};

        // Precomputed masks and safe inverse coefficients for branch-free degenerate paths.
        RealT use_notch_{0};
        RealT bypass_notch_{1};
        RealT use_4th_order_{0};
        RealT use_3rd_order_{0};
        RealT use_2nd_order_{0};
        RealT safe_inv_a4_{0};
        RealT safe_inv_a3_{0};
        RealT safe_inv_a2_{0};
        RealT use_T2_block_{1};
        RealT bypass_T2_block_{0};
        RealT use_T4_block_{1};
        RealT bypass_T4_block_{0};
        RealT use_T6_block_{1};
        RealT bypass_T6_block_{0};

        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        /// Device operating point on system base.
        RealT input_{0};
        RealT output_{ZERO<RealT>};
      };

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
