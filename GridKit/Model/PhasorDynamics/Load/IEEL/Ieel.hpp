/**
 * @file Ieel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEL load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/IeelData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Ieel`.
    enum class IeelInternalVariables : size_t
    {
      IR, ///< \f$I_r\f$ Terminal current, real component (system base)
      II, ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Ieel`.
    enum class IeelExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class IeelCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Exponential voltage- and frequency-dependent load model.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ieel : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename IeelData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Ieel, IeelData>;

      static constexpr auto Y_IR = static_cast<size_t>(IeelInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(IeelInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(IeelExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(IeelExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(IeelExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(IeelCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(IeelCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = IEEL_MANIFEST;

      explicit Ieel(const ModelDataT& data);
      ~Ieel() override;

      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setIndices() override final;
      void gather() override final;
      void scatter() override final;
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

      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       h);

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
      RealT a1_{ONE<RealT>};
      RealT a2_{ZERO<RealT>};
      RealT a3_{ZERO<RealT>};
      RealT a4_{ONE<RealT>};
      RealT a5_{ZERO<RealT>};
      RealT a6_{ZERO<RealT>};
      RealT a7_{ZERO<RealT>};
      RealT a8_{ZERO<RealT>};
      RealT n1_{ONE<RealT>};
      RealT n2_{ZERO<RealT>};
      RealT n3_{ZERO<RealT>};
      RealT n4_{static_cast<RealT>(2.0)};
      RealT n5_{ZERO<RealT>};
      RealT n6_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Pload_{ZERO<RealT>};
      RealT Qload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
