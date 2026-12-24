/**
 * @file Bpagh.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAGH governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/BpaghData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Bpagh`.
      enum class BpaghInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        G,     ///< \f$g\f$ Gate power (component base)
        V,     ///< \f$v\f$ Gate velocity
        XD,    ///< \f$x_d\f$ Dashpot state (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Bpagh`.
      enum class BpaghExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class BpaghCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type H hydro-mechanical governor with a dashpot and a linear penstock turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpagh : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaghData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpagh, BpaghData>;

        static constexpr auto XT    = static_cast<size_t>(BpaghInternalVariables::XT);
        static constexpr auto G     = static_cast<size_t>(BpaghInternalVariables::G);
        static constexpr auto V     = static_cast<size_t>(BpaghInternalVariables::V);
        static constexpr auto XD    = static_cast<size_t>(BpaghInternalVariables::XD);
        static constexpr auto PMECH = static_cast<size_t>(BpaghInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(BpaghExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(BpaghExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(BpaghExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = BPAGH_MANIFEST;

        explicit Bpagh(const ModelDataT& data);
        ~Bpagh() override;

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
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K1_{ONE<RealT>};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Tg_{static_cast<RealT>(0.2)};
        RealT Tp_{static_cast<RealT>(0.04)};
        RealT Pup_{static_cast<RealT>(0.1)};
        RealT Pdown_{static_cast<RealT>(-0.1)};
        RealT Pmax_{ONE<RealT>};
        RealT Dd_{static_cast<RealT>(0.3)};
        RealT Td_{static_cast<RealT>(5.0)};
        RealT Tw_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
