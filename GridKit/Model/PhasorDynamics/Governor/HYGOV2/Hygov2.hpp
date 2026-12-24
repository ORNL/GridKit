/**
 * @file Hygov2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOV2 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Hygov2`.
      enum class Hygov2InternalVariables : size_t
      {
        XI,    ///< \f$x_I\f$ Integral of the speed deviation
        XA,    ///< \f$x_A\f$ Governor integrator state
        XV,    ///< \f$x_V\f$ Gate servo lead-lag state
        XR,    ///< \f$x_R\f$ Temporary droop state (component base)
        XG,    ///< \f$x_G\f$ Gate integrator state (component base)
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        G,     ///< \f$g\f$ Gate position (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Hygov2`.
      enum class Hygov2ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Hygov2CouplingTerms : size_t
      {
      };

      /**
       * @brief Hydro turbine-governor model with a proportional-integral speed signal and a linear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hygov2 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Hygov2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hygov2, Hygov2Data>;

        static constexpr auto XI    = static_cast<size_t>(Hygov2InternalVariables::XI);
        static constexpr auto XA    = static_cast<size_t>(Hygov2InternalVariables::XA);
        static constexpr auto XV    = static_cast<size_t>(Hygov2InternalVariables::XV);
        static constexpr auto XR    = static_cast<size_t>(Hygov2InternalVariables::XR);
        static constexpr auto XG    = static_cast<size_t>(Hygov2InternalVariables::XG);
        static constexpr auto XT    = static_cast<size_t>(Hygov2InternalVariables::XT);
        static constexpr auto G     = static_cast<size_t>(Hygov2InternalVariables::G);
        static constexpr auto PMECH = static_cast<size_t>(Hygov2InternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(Hygov2ExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Hygov2ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Hygov2ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = HYGOV2_MANIFEST;

        explicit Hygov2(const ModelDataT& data);
        ~Hygov2() override;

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
        RealT Kp_{static_cast<RealT>(2.0)};
        RealT Ki_{static_cast<RealT>(0.02)};
        RealT Ka_{static_cast<RealT>(5.0)};
        RealT T1_{ONE<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T3_{ONE<RealT>};
        RealT T4_{static_cast<RealT>(0.05)};
        RealT T5_{ONE<RealT>};
        RealT T6_{static_cast<RealT>(0.5)};
        RealT Tr_{static_cast<RealT>(10.0)};
        RealT Rtemp_{static_cast<RealT>(0.5)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Vgmax_{static_cast<RealT>(0.2)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Pmax_{ONE<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
