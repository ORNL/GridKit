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
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Hrsgsimple`.
      enum class HrsgsimpleInternalVariables : size_t
      {
        XP,    ///< \f$x_P\f$ Turbine power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Hrsgsimple`.
      enum class HrsgsimpleExternalVariables : size_t
      {
        PSOURCE1, ///< \f$P_\mathrm{s}^{(1)}\f$ Mechanical power of source generator 1 on system base
        PSOURCE2, ///< \f$P_\mathrm{s}^{(2)}\f$ Mechanical power of source generator 2 on system base
        PSOURCE3, ///< \f$P_\mathrm{s}^{(3)}\f$ Mechanical power of source generator 3 on system base
        PSOURCE4, ///< \f$P_\mathrm{s}^{(4)}\f$ Mechanical power of source generator 4 on system base
        PSOURCE5, ///< \f$P_\mathrm{s}^{(5)}\f$ Mechanical power of source generator 5 on system base
        PSOURCE6, ///< \f$P_\mathrm{s}^{(6)}\f$ Mechanical power of source generator 6 on system base
      };

      enum class HrsgsimpleCouplingTerms : size_t
      {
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
        using ModelDataT   = typename HrsgsimpleData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hrsgsimple, HrsgsimpleData>;

        static constexpr auto XP    = static_cast<size_t>(HrsgsimpleInternalVariables::XP);
        static constexpr auto PMECH = static_cast<size_t>(HrsgsimpleInternalVariables::PMECH);

        static constexpr auto PSOURCE1 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE1);
        static constexpr auto PSOURCE2 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE2);
        static constexpr auto PSOURCE3 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE3);
        static constexpr auto PSOURCE4 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE4);
        static constexpr auto PSOURCE5 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE5);
        static constexpr auto PSOURCE6 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE6);

      public:
        static constexpr const auto& manifest = HRSGSIMPLE_MANIFEST;

        explicit Hrsgsimple(const ModelDataT& data);
        ~Hrsgsimple() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT psource1_{ZERO<RealT>};
        RealT psource2_{ZERO<RealT>};
        RealT psource3_{ZERO<RealT>};
        RealT psource4_{ZERO<RealT>};
        RealT psource5_{ZERO<RealT>};
        RealT psource6_{ZERO<RealT>};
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

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
