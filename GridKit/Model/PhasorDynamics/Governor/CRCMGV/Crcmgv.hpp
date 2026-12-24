/**
 * @file Crcmgv.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CRCMGV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/CrcmgvData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Crcmgv`.
      enum class CrcmgvInternalVariables : size_t
      {
        XW,      ///< \f$x_\omega^\mathrm{HP}\f$ High-pressure droop signal (component base)
        P3,      ///< \f$P_3^\mathrm{HP}\f$ High-pressure servo output (component base)
        P4,      ///< \f$P_4^\mathrm{HP}\f$ High-pressure steam chest power (component base)
        XT,      ///< \f$x_\mathrm{T}^\mathrm{HP}\f$ High-pressure turbine lead-lag state (component base)
        XWLP,    ///< \f$x_\omega^\mathrm{LP}\f$ Low-pressure droop signal
        P3LP,    ///< \f$P_3^\mathrm{LP}\f$ Low-pressure servo output
        P4LP,    ///< \f$P_4^\mathrm{LP}\f$ Low-pressure steam chest power
        XTLP,    ///< \f$x_\mathrm{T}^\mathrm{LP}\f$ Low-pressure turbine lead-lag state
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External variables of a `Crcmgv`.
      enum class CrcmgvExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega^\mathrm{HP}\f$ High-pressure machine speed deviation
        OMEGALP, ///< \f$\omega^\mathrm{LP}\f$ Low-pressure machine speed deviation
        PREF,    ///< \f$P^\mathrm{ref,HP}\f$ High-pressure power reference on system base
        PREFLP,  ///< \f$P^\mathrm{ref,LP}\f$ Low-pressure power reference on system base
        VR,
        VI,
      };

      enum class CrcmgvCouplingTerms : size_t
      {
      };

      /**
       * @brief Cross-compound turbine-governor model for a high- and a low-pressure machine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Crcmgv : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename CrcmgvData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Crcmgv, CrcmgvData>;

        static constexpr auto XW      = static_cast<size_t>(CrcmgvInternalVariables::XW);
        static constexpr auto P3      = static_cast<size_t>(CrcmgvInternalVariables::P3);
        static constexpr auto P4      = static_cast<size_t>(CrcmgvInternalVariables::P4);
        static constexpr auto XT      = static_cast<size_t>(CrcmgvInternalVariables::XT);
        static constexpr auto XWLP    = static_cast<size_t>(CrcmgvInternalVariables::XWLP);
        static constexpr auto P3LP    = static_cast<size_t>(CrcmgvInternalVariables::P3LP);
        static constexpr auto P4LP    = static_cast<size_t>(CrcmgvInternalVariables::P4LP);
        static constexpr auto XTLP    = static_cast<size_t>(CrcmgvInternalVariables::XTLP);
        static constexpr auto PMECH   = static_cast<size_t>(CrcmgvInternalVariables::PMECH);
        static constexpr auto PMECHLP = static_cast<size_t>(CrcmgvInternalVariables::PMECHLP);

        static constexpr auto OMEGA   = static_cast<size_t>(CrcmgvExternalVariables::OMEGA);
        static constexpr auto OMEGALP = static_cast<size_t>(CrcmgvExternalVariables::OMEGALP);
        static constexpr auto PREF    = static_cast<size_t>(CrcmgvExternalVariables::PREF);
        static constexpr auto PREFLP  = static_cast<size_t>(CrcmgvExternalVariables::PREFLP);
        static constexpr auto VR      = static_cast<size_t>(CrcmgvExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(CrcmgvExternalVariables::VI);

      public:
        static constexpr const auto& manifest = CRCMGV_MANIFEST;

        explicit Crcmgv(const ModelDataT& data);
        ~Crcmgv() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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
        RealT pmechlp_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT speedlp_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT preflp_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT mvalp_{ZERO<RealT>};
        RealT PmaxHP_{ONE<RealT>};
        RealT RHP_{static_cast<RealT>(0.05)};
        RealT T1HP_{static_cast<RealT>(0.2)};
        RealT FHP_{static_cast<RealT>(0.3)};
        RealT T3HP_{static_cast<RealT>(0.1)};
        RealT T4HP_{static_cast<RealT>(0.3)};
        RealT T5HP_{static_cast<RealT>(8.0)};
        RealT DHHP_{ZERO<RealT>};
        RealT PmaxLP_{ONE<RealT>};
        RealT RLP_{static_cast<RealT>(0.05)};
        RealT T1LP_{static_cast<RealT>(0.2)};
        RealT FLP_{static_cast<RealT>(0.3)};
        RealT T3LP_{static_cast<RealT>(0.1)};
        RealT T4LP_{static_cast<RealT>(0.3)};
        RealT T5LP_{static_cast<RealT>(8.0)};
        RealT DHLP_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT scale_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
