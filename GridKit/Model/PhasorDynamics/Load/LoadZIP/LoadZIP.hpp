#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class LoadZIPInternalVariables : size_t
    {
      IR,
      II,
    };

    enum class LoadZIPExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class LoadZIPCouplingTerms : size_t
    {
      IR,
      II,
    };

    /*!
     * @brief Implementation of a ZIP load.
     *
     */
    template <typename scalar_type, typename index_type>
    class LoadZIP : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::f_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT = typename LoadZIPData<RealT, IdxT>::View;
      using MonitorT   = Model::VariableMonitor<LoadZIP, LoadZIPData>;

      static constexpr auto Y_IR = static_cast<size_t>(LoadZIPInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(LoadZIPInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(LoadZIPExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(LoadZIPExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(LoadZIPCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(LoadZIPCouplingTerms::II);

    public:
      static constexpr const auto& manifest = LOADZIP_MANIFEST;

      explicit LoadZIP(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      ~LoadZIP();

      int  setGridKitComponentID(IdxT) override final;
      int  setIndices() override final;
      int  initialize() override final;
      int  tagDifferentiable() override final;
      int  setAbsoluteTolerance(RealT rel_tol) override final;
      void gather() override final;
      int  evaluateResidual() override final;
      void scatter() override final;
      int  evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final
      {
        Model::ConfigurationChecks checks("LoadZIP");
        bus_ports_.verify(checks, this->parent_);
        return checks;
      }

    public:
      void setAlphaI(RealT alphaI)
      {
        alphaI_ = alphaI;
        setDerivedParams();
      }

      void setAlphaP(RealT alphaP)
      {
        alphaP_ = alphaP;
        setDerivedParams();
      }

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParams();

      const Model::VariableMonitorBase* getMonitor() const override;

    public:
      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      /// Initial terminal current on system base
      RealT                               ir_{0};
      RealT                               ii_{0};
      /// ZIP anchor voltage, derived from the bus voltage at initialization
      RealT                               Vnom_{1.0};
      RealT                               alphaI_{0};
      RealT                               alphaP_{0};
      RealT                               G_{0};
      RealT                               B_{0};
      RealT                               alphaZ_{1.0};

      std::unique_ptr<MonitorT> monitor_;
      bool                      in_service_{true};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
