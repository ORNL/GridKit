/**
 * @file Extl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXTL load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/ExtlData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Extl`.
    enum class ExtlInternalVariables : size_t
    {
      PMULT, ///< \f$m_P\f$ Active-power multiplier
      QMULT, ///< \f$m_Q\f$ Reactive-power multiplier
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class ExtlExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class ExtlCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Load restoration model with integral power recovery.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Extl : public Component<scalar_type, index_type>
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
      using ModelDataT = typename ExtlData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Extl, ExtlData>;

      static constexpr auto PMULT = static_cast<size_t>(ExtlInternalVariables::PMULT);
      static constexpr auto QMULT = static_cast<size_t>(ExtlInternalVariables::QMULT);
      static constexpr auto Y_IR  = static_cast<size_t>(ExtlInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(ExtlInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(ExtlExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(ExtlExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(ExtlCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(ExtlCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = EXTL_MANIFEST;

      explicit Extl(const ModelDataT& data);
      ~Extl() override;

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

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT Kp_{static_cast<RealT>(0.1)};
      RealT Pmltmx_{static_cast<RealT>(1.5)};
      RealT Pmltmn_{static_cast<RealT>(0.5)};
      RealT Kq_{static_cast<RealT>(0.1)};
      RealT Qmltmx_{static_cast<RealT>(1.5)};
      RealT Qmltmn_{static_cast<RealT>(0.5)};

      /// Derived from the parameters and the initial operating point
      RealT Vinit_{ZERO<RealT>};
      RealT Gload_{ZERO<RealT>};
      RealT Bload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
