/**
 * @file Stbsvc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STBSVC stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/StbsvcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Stbsvc`.
      enum class StbsvcInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Filtered first input
        X2,  ///< \f$x_2\f$ First lead-lag state
        X3,  ///< \f$x_3\f$ Filtered second input
        X4,  ///< \f$x_4\f$ Second lead-lag state
        X5,  ///< \f$x_5\f$ Washout state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Stbsvc`.
      enum class StbsvcExternalVariables : size_t
      {
        INPUT1, ///< \f$u_1\f$ First stabilizer input
        INPUT2, ///< \f$u_2\f$ Second stabilizer input
      };

      enum class StbsvcCouplingTerms : size_t
      {
      };

      /**
       * @brief Supplementary dual-input stabilizer model for a static var compensator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stbsvc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename StbsvcData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stbsvc, StbsvcData>;

        static constexpr auto X1  = static_cast<size_t>(StbsvcInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(StbsvcInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(StbsvcInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(StbsvcInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(StbsvcInternalVariables::X5);
        static constexpr auto VSS = static_cast<size_t>(StbsvcInternalVariables::VSS);

        static constexpr auto INPUT1 = static_cast<size_t>(StbsvcExternalVariables::INPUT1);
        static constexpr auto INPUT2 = static_cast<size_t>(StbsvcExternalVariables::INPUT2);

      public:
        static constexpr const auto& manifest = STBSVC_MANIFEST;

        explicit Stbsvc(const ModelDataT& data);
        ~Stbsvc() override;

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
        RealT Ks1_{ONE<RealT>};
        RealT Ts7_{static_cast<RealT>(0.02)};
        RealT Ts8_{static_cast<RealT>(0.1)};
        RealT Ts9_{static_cast<RealT>(0.05)};
        RealT Ts13_{static_cast<RealT>(10.0)};
        RealT Ts14_{static_cast<RealT>(10.0)};
        RealT Ks3_{static_cast<RealT>(0.1)};
        RealT Vscs_{static_cast<RealT>(0.1)};
        RealT Ks2_{ZERO<RealT>};
        RealT Ts10_{static_cast<RealT>(0.02)};
        RealT Ts11_{ZERO<RealT>};
        RealT Ts12_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT wo_on_{ZERO<RealT>};
        RealT KW_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
