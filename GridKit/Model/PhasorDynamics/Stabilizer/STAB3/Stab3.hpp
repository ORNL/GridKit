/**
 * @file Stab3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STAB3 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB3/Stab3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Stab3`.
      enum class Stab3InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Measured electrical power (component base)
        X2,  ///< \f$x_2\f$ Lag state (component base)
        X3,  ///< \f$x_3\f$ Reset block state (component base)
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Stab3`.
      enum class Stab3ExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class Stab3CouplingTerms : size_t
      {
      };

      /**
       * @brief Power-sensitive stabilizer model with two lags and a reset block.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stab3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Stab3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stab3, Stab3Data>;

        static constexpr auto X1  = static_cast<size_t>(Stab3InternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Stab3InternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Stab3InternalVariables::X3);
        static constexpr auto VSS = static_cast<size_t>(Stab3InternalVariables::VSS);

        static constexpr auto PELEC = static_cast<size_t>(Stab3ExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = STAB3_MANIFEST;

        explicit Stab3(const ModelDataT& data);
        ~Stab3() override;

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
        RealT Tt_{static_cast<RealT>(0.02)};
        RealT Tx1_{static_cast<RealT>(0.15)};
        RealT Tx2_{static_cast<RealT>(2.0)};
        RealT Kx_{ONE<RealT>};
        RealT Vlim_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT Pref_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
