/**
 * @file Bpaeg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAEG exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEG/BpaegData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaeg`.
      enum class BpaegInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VA,  ///< \f$V_A\f$ Voltage-regulator amplifier output
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
      };

      /// External variables of a `Bpaeg`.
      enum class BpaegExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VR,
        VI,
      };

      enum class BpaegCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type EG SCR equivalent excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaeg : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename BpaegData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaeg, BpaegData>;

        static constexpr auto EFD = static_cast<size_t>(BpaegInternalVariables::EFD);
        static constexpr auto VA  = static_cast<size_t>(BpaegInternalVariables::VA);
        static constexpr auto XF  = static_cast<size_t>(BpaegInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpaegInternalVariables::EV);

        static constexpr auto VREF = static_cast<size_t>(BpaegExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(BpaegExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(BpaegExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(BpaegExternalVariables::VI);

      public:
        static constexpr const auto& manifest = BPAEG_MANIFEST;

        explicit Bpaeg(const ModelDataT& data);
        ~Bpaeg() override;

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

        RealT efd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(100.0)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Ta1_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(6.0)};
        RealT Vrmin_{static_cast<RealT>(-5.0)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
