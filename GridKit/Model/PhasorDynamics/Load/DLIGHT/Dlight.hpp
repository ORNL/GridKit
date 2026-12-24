/**
 * @file Dlight.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DLIGHT load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/DLIGHT/DlightData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Dlight`.
    enum class DlightInternalVariables : size_t
    {
      LIT, ///< \f$\lambda\f$ Fraction of lit lamps
      IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
      II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class DlightExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class DlightCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Discharge lighting load model with low-voltage extinction.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Dlight : public Component<scalar_type, index_type>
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
      using ModelDataT = typename DlightData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Dlight, DlightData>;

      static constexpr auto LIT  = static_cast<size_t>(DlightInternalVariables::LIT);
      static constexpr auto Y_IR = static_cast<size_t>(DlightInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(DlightInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(DlightExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(DlightExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(DlightCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(DlightCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = DLIGHT_MANIFEST;

      explicit Dlight(const ModelDataT& data);
      ~Dlight() override;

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
      RealT Pcoeff_{ONE<RealT>};
      RealT Qcoeff_{static_cast<RealT>(4.5)};
      RealT Vbreak_{static_cast<RealT>(0.75)};
      RealT Vext_{static_cast<RealT>(0.65)};

      /// Derived from the parameters and the initial operating point
      RealT Tlit_{ZERO<RealT>};
      RealT Pload_{ZERO<RealT>};
      RealT Qload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
