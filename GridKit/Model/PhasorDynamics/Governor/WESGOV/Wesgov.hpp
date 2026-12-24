/**
 * @file Wesgov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WESGOV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/WesgovData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wesgov`.
      enum class WesgovInternalVariables : size_t
      {
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        XI,    ///< \f$x_\mathrm{I}\f$ Control integrator (component base)
        VALVE, ///< \f$V\f$ Valve power (component base)
        PT,    ///< \f$P_\mathrm{T}\f$ Turbine power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wesgov`.
      enum class WesgovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Speed-load reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class WesgovCouplingTerms : size_t
      {
      };

      /**
       * @brief Westinghouse digital gas turbine-governor model with proportional-integral control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wesgov : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WesgovData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wesgov, WesgovData>;

        static constexpr auto PMEAS = static_cast<size_t>(WesgovInternalVariables::PMEAS);
        static constexpr auto XI    = static_cast<size_t>(WesgovInternalVariables::XI);
        static constexpr auto VALVE = static_cast<size_t>(WesgovInternalVariables::VALVE);
        static constexpr auto PT    = static_cast<size_t>(WesgovInternalVariables::PT);
        static constexpr auto PMECH = static_cast<size_t>(WesgovInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(WesgovExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(WesgovExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(WesgovExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(WesgovExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = WESGOV_MANIFEST;

        explicit Wesgov(const ModelDataT& data);
        ~Wesgov() override;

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
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT DeltaTC_{ZERO<RealT>};
        RealT DeltaTP_{ZERO<RealT>};
        RealT Droop_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ti_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.3)};
        RealT Alim_{ZERO<RealT>};
        RealT Tpe_{static_cast<RealT>(0.1)};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
