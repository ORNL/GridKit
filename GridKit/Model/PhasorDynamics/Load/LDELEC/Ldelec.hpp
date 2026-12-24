/**
 * @file Ldelec.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LDELEC load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDELEC/LdelecData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Ldelec`.
    enum class LdelecInternalVariables : size_t
    {
      G,  ///< \f$G\f$ Load conductance (system base)
      IR, ///< \f$I_r\f$ Terminal current, real component (system base)
      II, ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class LdelecExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class LdelecCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Constant-power electronic load model with low-voltage cut-out.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Ldelec : public Component<scalar_type, index_type>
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
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename LdelecData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Ldelec, LdelecData>;

      static constexpr auto G    = static_cast<size_t>(LdelecInternalVariables::G);
      static constexpr auto Y_IR = static_cast<size_t>(LdelecInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(LdelecInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(LdelecExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(LdelecExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(LdelecCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(LdelecCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = LDELEC_MANIFEST;

      explicit Ldelec(const ModelDataT& data);
      ~Ldelec() override;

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
      RealT Vd1_{static_cast<RealT>(0.7)};
      RealT Vd2_{static_cast<RealT>(0.5)};
      RealT Frcel_{ONE<RealT>};
      RealT pfel_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT Tg_{ZERO<RealT>};
      RealT Pel0_{ZERO<RealT>};
      RealT kq_{ZERO<RealT>};
      RealT Bsh_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
