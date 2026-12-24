/**
 * @file Pss3b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS3B stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3B/Pss3bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Pss3b`.
      enum class Pss3bInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Filtered first input
        X2,  ///< \f$x_2\f$ Filtered second input
        X3,  ///< \f$x_3\f$ First input washout state
        X4,  ///< \f$x_4\f$ Second input washout state
        X5,  ///< \f$x_5\f$ Common washout state
        X6,  ///< \f$x_6\f$ First filter internal state
        X7,  ///< \f$x_7\f$ First filter output state
        X8,  ///< \f$x_8\f$ Second filter internal state
        X9,  ///< \f$x_9\f$ Second filter output state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Pss3b`.
      enum class Pss3bExternalVariables : size_t
      {
        INPUT1, ///< \f$u_1\f$ First stabilizer input
        INPUT2, ///< \f$u_2\f$ Second stabilizer input
      };

      enum class Pss3bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE PSS3B dual-input stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss3b : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Pss3bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss3b, Pss3bData>;

        static constexpr auto X1  = static_cast<size_t>(Pss3bInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Pss3bInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Pss3bInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Pss3bInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Pss3bInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Pss3bInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(Pss3bInternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(Pss3bInternalVariables::X8);
        static constexpr auto X9  = static_cast<size_t>(Pss3bInternalVariables::X9);
        static constexpr auto VSS = static_cast<size_t>(Pss3bInternalVariables::VSS);

        static constexpr auto INPUT1 = static_cast<size_t>(Pss3bExternalVariables::INPUT1);
        static constexpr auto INPUT2 = static_cast<size_t>(Pss3bExternalVariables::INPUT2);

      public:
        static constexpr const auto& manifest = PSS3B_MANIFEST;

        explicit Pss3b(const ModelDataT& data);
        ~Pss3b() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT output_{ZERO<RealT>};
        RealT input1_{ZERO<RealT>};
        RealT input2_{ZERO<RealT>};
        RealT K1_{static_cast<RealT>(-0.3)};
        RealT T1_{static_cast<RealT>(0.012)};
        RealT Tw1_{static_cast<RealT>(0.3)};
        RealT K2_{static_cast<RealT>(15.0)};
        RealT T2_{static_cast<RealT>(0.012)};
        RealT Tw2_{static_cast<RealT>(0.3)};
        RealT Tw3_{static_cast<RealT>(0.6)};
        RealT A1_{static_cast<RealT>(0.359)};
        RealT A2_{static_cast<RealT>(0.586)};
        RealT A3_{static_cast<RealT>(0.429)};
        RealT A4_{static_cast<RealT>(0.564)};
        RealT A5_{static_cast<RealT>(0.001)};
        RealT A6_{ZERO<RealT>};
        RealT A7_{static_cast<RealT>(0.031)};
        RealT A8_{ZERO<RealT>};
        RealT Vstmax_{static_cast<RealT>(0.1)};
        RealT Vstmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT tw1_on_{ZERO<RealT>};
        RealT tw2_on_{ZERO<RealT>};
        RealT tw3_on_{ZERO<RealT>};
        RealT f12_on_{ZERO<RealT>};
        RealT f10_on_{ZERO<RealT>};
        RealT R12_{ZERO<RealT>};
        RealT R11_{ZERO<RealT>};
        RealT f22_on_{ZERO<RealT>};
        RealT f20_on_{ZERO<RealT>};
        RealT R22_{ZERO<RealT>};
        RealT R21_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
