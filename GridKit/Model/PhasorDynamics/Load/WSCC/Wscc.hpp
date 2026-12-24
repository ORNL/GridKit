/**
 * @file Wscc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WSCC load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/WsccData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Wscc`.
    enum class WsccInternalVariables : size_t
    {
      IR, ///< \f$I_r\f$ Terminal current, real component (system base)
      II, ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Wscc`.
    enum class WsccExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class WsccCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Polynomial voltage-dependent load model with a linear frequency term.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Wscc : public Component<scalar_type, index_type>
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
      using ModelDataT   = typename WsccData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Wscc, WsccData>;

      static constexpr auto Y_IR = static_cast<size_t>(WsccInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(WsccInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(WsccExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(WsccExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(WsccExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(WsccCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(WsccCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = WSCC_MANIFEST;

      explicit Wscc(const ModelDataT& data);
      ~Wscc() override;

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
      void setDerivedParameters();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
      RealT p1_{ZERO<RealT>};
      RealT q1_{ONE<RealT>};
      RealT p2_{ONE<RealT>};
      RealT q2_{ZERO<RealT>};
      RealT p3_{ZERO<RealT>};
      RealT q3_{ZERO<RealT>};
      RealT p4_{ZERO<RealT>};
      RealT q4_{ZERO<RealT>};
      RealT lpd_{ZERO<RealT>};
      RealT lqd_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT whole_{ZERO<RealT>};
      RealT Pload_{ZERO<RealT>};
      RealT Qload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
