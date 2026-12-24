/**
 * @file Motorcmp.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MOTORCMP load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTORCMP/MotorcmpData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Motorcmp`.
    enum class MotorcmpInternalVariables : size_t
    {
      OMEGA, ///< \f$\omega\f$ Speed deviation
      EPR,   ///< \f$E'_r\f$ Transient voltage, real component
      EPI,   ///< \f$E'_i\f$ Transient voltage, imaginary component
      EPPR,  ///< \f$E''_r\f$ Sub-transient voltage, real component
      EPPI,  ///< \f$E''_i\f$ Sub-transient voltage, imaginary component
      MIR,   ///< \f$I_{\mathrm{m},r}\f$ Motor current, real component
      MII,   ///< \f$I_{\mathrm{m},i}\f$ Motor current, imaginary component
      IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
      II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    enum class MotorcmpExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class MotorcmpCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Induction motor load model of the composite load models.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Motorcmp : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::freq_system_base_;
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename MotorcmpData<RealT, IdxT>::View;
      using BusPortsT  = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT   = Model::VariableMonitor<Motorcmp, MotorcmpData>;

      static constexpr auto OMEGA = static_cast<size_t>(MotorcmpInternalVariables::OMEGA);
      static constexpr auto EPR   = static_cast<size_t>(MotorcmpInternalVariables::EPR);
      static constexpr auto EPI   = static_cast<size_t>(MotorcmpInternalVariables::EPI);
      static constexpr auto EPPR  = static_cast<size_t>(MotorcmpInternalVariables::EPPR);
      static constexpr auto EPPI  = static_cast<size_t>(MotorcmpInternalVariables::EPPI);
      static constexpr auto MIR   = static_cast<size_t>(MotorcmpInternalVariables::MIR);
      static constexpr auto MII   = static_cast<size_t>(MotorcmpInternalVariables::MII);
      static constexpr auto Y_IR  = static_cast<size_t>(MotorcmpInternalVariables::IR);
      static constexpr auto Y_II  = static_cast<size_t>(MotorcmpInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(MotorcmpExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(MotorcmpExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(MotorcmpCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(MotorcmpCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = MOTORCMP_MANIFEST;

      explicit Motorcmp(const ModelDataT& data);
      ~Motorcmp() override;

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
      RealT Lfm_{static_cast<RealT>(0.75)};
      RealT Ra_{static_cast<RealT>(0.03)};
      RealT Ls_{static_cast<RealT>(1.8)};
      RealT Lp_{static_cast<RealT>(0.19)};
      RealT Lpp_{static_cast<RealT>(0.14)};
      RealT Tpo_{static_cast<RealT>(0.2)};
      RealT Tppo_{static_cast<RealT>(0.0026)};
      RealT H_{static_cast<RealT>(0.5)};
      RealT Etrq_{static_cast<RealT>(2.0)};
      RealT Ftr1_{ZERO<RealT>};
      RealT Ftr2_{ZERO<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT dXs_{ZERO<RealT>};
      RealT Xsrc_{ZERO<RealT>};
      RealT Tk_{ZERO<RealT>};
      RealT dXp_{ZERO<RealT>};
      RealT Tload_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
