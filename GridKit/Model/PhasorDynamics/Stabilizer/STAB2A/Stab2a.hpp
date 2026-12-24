/**
 * @file Stab2a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STAB2A stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Stab2a`.
      enum class Stab2aInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First washout state (component base)
        X2,  ///< \f$x_2\f$ Second washout state (component base)
        X3,  ///< \f$x_3\f$ Third washout state (component base)
        X4,  ///< \f$x_4\f$ Lag path state
        X5,  ///< \f$x_5\f$ First output lag state
        X6,  ///< \f$x_6\f$ Second output lag state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Stab2a`.
      enum class Stab2aExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class Stab2aCouplingTerms : size_t
      {
      };

      /**
       * @brief Power-sensitive stabilizer model with three washouts and a double output lag.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stab2a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Stab2aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stab2a, Stab2aData>;

        static constexpr auto X1  = static_cast<size_t>(Stab2aInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Stab2aInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Stab2aInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Stab2aInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Stab2aInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Stab2aInternalVariables::X6);
        static constexpr auto VSS = static_cast<size_t>(Stab2aInternalVariables::VSS);

        static constexpr auto PELEC = static_cast<size_t>(Stab2aExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = STAB2A_MANIFEST;

        explicit Stab2a(const ModelDataT& data);
        ~Stab2a() override;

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
        RealT K2_{ONE<RealT>};
        RealT T2_{static_cast<RealT>(4.0)};
        RealT K3_{ONE<RealT>};
        RealT T3_{static_cast<RealT>(2.0)};
        RealT K4_{static_cast<RealT>(0.5)};
        RealT K5_{ONE<RealT>};
        RealT T5_{static_cast<RealT>(0.05)};
        RealT Hlim_{static_cast<RealT>(0.05)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
