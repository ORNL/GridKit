/**
 * @file Wt2p.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT2P aerodynamic model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2P/Wt2pData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wt2p`.
      enum class Wt2pInternalVariables : size_t
      {
        PF,    ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XI,    ///< \f$x_I\f$ Controller integrator (component base)
        P1,    ///< \f$P_1\f$ First lag output (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
        ERR,   ///< \f$e\f$ Controller error
        PC,    ///< \f$P_\mathrm{c}\f$ Limited controller output (component base)
      };

      /// External variables of a `Wt2p`.
      enum class Wt2pExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      enum class Wt2pCouplingTerms : size_t
      {
      };

      /**
       * @brief Pseudo-governor model of type 2 wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt2p : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt2pData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt2p, Wt2pData>;

        static constexpr auto PF    = static_cast<size_t>(Wt2pInternalVariables::PF);
        static constexpr auto XI    = static_cast<size_t>(Wt2pInternalVariables::XI);
        static constexpr auto P1    = static_cast<size_t>(Wt2pInternalVariables::P1);
        static constexpr auto PMECH = static_cast<size_t>(Wt2pInternalVariables::PMECH);
        static constexpr auto ERR   = static_cast<size_t>(Wt2pInternalVariables::ERR);
        static constexpr auto PC    = static_cast<size_t>(Wt2pInternalVariables::PC);

        static constexpr auto OMEGA = static_cast<size_t>(Wt2pExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Wt2pExternalVariables::PELEC);
        static constexpr auto WREF  = static_cast<size_t>(Wt2pExternalVariables::WREF);
        static constexpr auto PREF  = static_cast<size_t>(Wt2pExternalVariables::PREF);

      public:
        static constexpr const auto& manifest = WT2P_MANIFEST;

        explicit Wt2p(const ModelDataT& data);
        ~Wt2p() override;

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
        RealT wref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kdroop_{static_cast<RealT>(0.01)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{static_cast<RealT>(10.0)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT Tpe_{static_cast<RealT>(0.1)};
        RealT Pimax_{ONE<RealT>};
        RealT Pimin_{ZERO<RealT>};
        RealT Kw_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
