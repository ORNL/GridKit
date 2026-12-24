/**
 * @file Wpidhy.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WPIDHY governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/WpidhyData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wpidhy`.
      enum class WpidhyInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        XREG,  ///< \f$x_\mathrm{reg}\f$ Filtered power droop
        X1,    ///< \f$x_1\f$ First-lag error
        XI,    ///< \f$x_I\f$ Integral of the first-lag error
        X2,    ///< \f$x_2\f$ Second-lag controller output
        V,     ///< \f$v\f$ Gate velocity demand
        G,     ///< \f$g\f$ Gate position (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wpidhy`.
      enum class WpidhyExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class WpidhyCouplingTerms : size_t
      {
      };

      /**
       * @brief Woodward PID hydro turbine-governor model with electrical power droop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wpidhy : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WpidhyData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wpidhy, WpidhyData>;

        static constexpr auto XT    = static_cast<size_t>(WpidhyInternalVariables::XT);
        static constexpr auto XREG  = static_cast<size_t>(WpidhyInternalVariables::XREG);
        static constexpr auto X1    = static_cast<size_t>(WpidhyInternalVariables::X1);
        static constexpr auto XI    = static_cast<size_t>(WpidhyInternalVariables::XI);
        static constexpr auto X2    = static_cast<size_t>(WpidhyInternalVariables::X2);
        static constexpr auto V     = static_cast<size_t>(WpidhyInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(WpidhyInternalVariables::G);
        static constexpr auto PGV   = static_cast<size_t>(WpidhyInternalVariables::PGV);
        static constexpr auto PMECH = static_cast<size_t>(WpidhyInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(WpidhyExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(WpidhyExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(WpidhyExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(WpidhyExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = WPIDHY_MANIFEST;

        explicit Wpidhy(const ModelDataT& data);
        ~Wpidhy() override;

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

        /// Evaluate the gate-to-power curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Treg_{static_cast<RealT>(0.1)};
        RealT Reg_{static_cast<RealT>(-0.05)};
        RealT Kp_{static_cast<RealT>(2.0)};
        RealT Ki_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.5)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Tb_{static_cast<RealT>(0.1)};
        RealT Velmax_{static_cast<RealT>(0.1)};
        RealT Velmin_{static_cast<RealT>(-0.1)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT D_{ZERO<RealT>};
        RealT G0_{static_cast<RealT>(0.1)};
        RealT G1_{static_cast<RealT>(0.4)};
        RealT P1_{static_cast<RealT>(0.4)};
        RealT G2_{static_cast<RealT>(0.8)};
        RealT P2_{static_cast<RealT>(0.9)};
        RealT P3_{static_cast<RealT>(1.05)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
