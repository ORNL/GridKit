/**
 * @file Wt4t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT4T power-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4tData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wt4t`.
      enum class Wt4tInternalVariables : size_t
      {
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XI,   ///< \f$x_I\f$ Regulator integrator (component base)
        XF,   ///< \f$x_f\f$ Washout state (component base)
        DP,   ///< \f$\Delta P\f$ Regulator output (component base)
        PORD, ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
      };

      /// External variables of a `Wt4t`.
      enum class Wt4tExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        PREF,  ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P_\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Wt4tCouplingTerms : size_t
      {
      };

      /**
       * @brief Simplified type 4 wind-turbine power controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt4t : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt4tData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt4t, Wt4tData>;

        static constexpr auto PF   = static_cast<size_t>(Wt4tInternalVariables::PF);
        static constexpr auto XI   = static_cast<size_t>(Wt4tInternalVariables::XI);
        static constexpr auto XF   = static_cast<size_t>(Wt4tInternalVariables::XF);
        static constexpr auto DP   = static_cast<size_t>(Wt4tInternalVariables::DP);
        static constexpr auto PORD = static_cast<size_t>(Wt4tInternalVariables::PORD);

        static constexpr auto PELEC = static_cast<size_t>(Wt4tExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(Wt4tExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Wt4tExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = WT4T_MANIFEST;

        explicit Wt4t(const ModelDataT& data);
        ~Wt4t() override;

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

        RealT pord_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT MWCap_{static_cast<RealT>(100.0)};
        RealT Tpw_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(0.08)};
        RealT Kip_{static_cast<RealT>(0.1)};
        RealT Tf_{static_cast<RealT>(0.1)};
        RealT Kf_{ZERO<RealT>};
        RealT dPmx_{static_cast<RealT>(0.1)};
        RealT dPmn_{static_cast<RealT>(-0.1)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
