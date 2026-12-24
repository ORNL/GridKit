/**
 * @file Ieesgo.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEESGO governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGO/IeesgoData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ieesgo`.
      enum class IeesgoInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ First droop lag state (component base)
        X2,    ///< \f$x_2\f$ Second droop lag state (component base)
        P4,    ///< \f$P_4\f$ Steam inlet power (component base)
        P5,    ///< \f$P_5\f$ Reheater power (component base)
        P6,    ///< \f$P_6\f$ Pressure stage power (component base)
        PV,    ///< \f$P_\mathrm{v}\f$ Limited power demand (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Ieesgo`.
      enum class IeesgoExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class IeesgoCouplingTerms : size_t
      {
      };

      /**
       * @brief Steam turbine-governor model with a filtered speed droop and three turbine stages.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieesgo : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename IeesgoData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieesgo, IeesgoData>;

        static constexpr auto X1    = static_cast<size_t>(IeesgoInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(IeesgoInternalVariables::X2);
        static constexpr auto P4    = static_cast<size_t>(IeesgoInternalVariables::P4);
        static constexpr auto P5    = static_cast<size_t>(IeesgoInternalVariables::P5);
        static constexpr auto P6    = static_cast<size_t>(IeesgoInternalVariables::P6);
        static constexpr auto PV    = static_cast<size_t>(IeesgoInternalVariables::PV);
        static constexpr auto PMECH = static_cast<size_t>(IeesgoInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(IeesgoExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(IeesgoExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(IeesgoExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = IEESGO_MANIFEST;

        explicit Ieesgo(const ModelDataT& data);
        ~Ieesgo() override;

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
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT T1_{static_cast<RealT>(0.01)};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.15)};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT T5_{static_cast<RealT>(8.0)};
        RealT T6_{static_cast<RealT>(0.4)};
        RealT K1_{static_cast<RealT>(20.0)};
        RealT K2_{static_cast<RealT>(0.7)};
        RealT K3_{static_cast<RealT>(0.43)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
