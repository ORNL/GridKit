/**
 * @file Bpainductionmotori.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAINDUCTIONMOTORI load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/BpainductionmotoriData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Bpainductionmotori`.
    enum class BpainductionmotoriInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class BpainductionmotoriExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class BpainductionmotoriCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Induction motor load model with a steady-state equivalent circuit.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Bpainductionmotori : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_component_base_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename BpainductionmotoriData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Bpainductionmotori, BpainductionmotoriData>;

      static constexpr auto OMEGA = static_cast<size_t>(BpainductionmotoriInternalVariables::OMEGA);
      static constexpr auto MIR   = static_cast<size_t>(BpainductionmotoriInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(BpainductionmotoriInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(BpainductionmotoriInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(BpainductionmotoriInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(BpainductionmotoriExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(BpainductionmotoriExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(BpainductionmotoriCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(BpainductionmotoriCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = BPAINDUCTIONMOTORI_MANIFEST;

      explicit Bpainductionmotori(const ModelDataT& data);
      ~Bpainductionmotori() override;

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
      RealT speed_{ZERO<RealT>};
      RealT bsh_{ZERO<RealT>};
      RealT mva_{static_cast<RealT>(100.0)};
      RealT Rs_{static_cast<RealT>(0.013)};
      RealT Xs_{static_cast<RealT>(0.067)};
      RealT Xm_{static_cast<RealT>(3.8)};
      RealT Rr_{static_cast<RealT>(0.009)};
      RealT Xr_{static_cast<RealT>(0.17)};
      RealT Emws_{static_cast<RealT>(70.0)};
      RealT A_{ONE<RealT>};
      RealT B_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT H_{ZERO<RealT>};
      RealT C_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
