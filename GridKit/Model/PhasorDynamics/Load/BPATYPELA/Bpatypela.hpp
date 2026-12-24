/**
 * @file Bpatypela.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPATYPELA load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPATYPELA/BpatypelaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Bpatypela`.
    enum class BpatypelaInternalVariables : size_t
    {
      IR, ///< \f$I_r\f$ Terminal current, real component (system base)
      II, ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Bpatypela`.
    enum class BpatypelaExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class BpatypelaCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Polynomial load model with a frequency-dependent constant-power part.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Bpatypela : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename BpatypelaData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Bpatypela, BpatypelaData>;

      static constexpr auto Y_IR = static_cast<size_t>(BpatypelaInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(BpatypelaInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(BpatypelaExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(BpatypelaExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(BpatypelaExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(BpatypelaCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(BpatypelaCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = BPATYPELA_MANIFEST;

      explicit Bpatypela(const ModelDataT& data);
      ~Bpatypela() override;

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
      RealT P1_{ZERO<RealT>};
      RealT P2_{ONE<RealT>};
      RealT P3_{ZERO<RealT>};
      RealT P4_{ZERO<RealT>};
      RealT Q1_{ONE<RealT>};
      RealT Q2_{ZERO<RealT>};
      RealT Q3_{ZERO<RealT>};
      RealT Q4_{ZERO<RealT>};
      RealT LDP_{ZERO<RealT>};
      RealT LDQ_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Pload_{ZERO<RealT>};
      RealT Qload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
