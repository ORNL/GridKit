/**
 * @file Stab4.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STAB4 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Stab4`.
      enum class Stab4InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Measured electrical power (component base)
        X2,  ///< \f$x_2\f$ Reset block state (component base)
        X3,  ///< \f$x_3\f$ First lead-lag state
        X4,  ///< \f$x_4\f$ Second lead-lag state
        X5,  ///< \f$x_5\f$ First output lag state
        X6,  ///< \f$x_6\f$ Unlimited stabilizer signal
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Stab4`.
      enum class Stab4ExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class Stab4CouplingTerms : size_t
      {
      };

      /**
       * @brief Power-sensitive stabilizer model with a reset block, two lead-lags and two lags.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stab4 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Stab4Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stab4, Stab4Data>;

        static constexpr auto X1  = static_cast<size_t>(Stab4InternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Stab4InternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Stab4InternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Stab4InternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Stab4InternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Stab4InternalVariables::X6);
        static constexpr auto VSS = static_cast<size_t>(Stab4InternalVariables::VSS);

        static constexpr auto PELEC = static_cast<size_t>(Stab4ExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = STAB4_MANIFEST;

        explicit Stab4(const ModelDataT& data);
        ~Stab4() override;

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
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kx_{ONE<RealT>};
        RealT Tt_{static_cast<RealT>(0.02)};
        RealT Tx1_{static_cast<RealT>(0.05)};
        RealT Tx2_{static_cast<RealT>(2.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Tb_{static_cast<RealT>(0.1)};
        RealT Tc_{static_cast<RealT>(0.05)};
        RealT Td_{static_cast<RealT>(0.02)};
        RealT Te_{static_cast<RealT>(0.02)};
        RealT L1_{static_cast<RealT>(-0.05)};
        RealT L2_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT Pref_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
