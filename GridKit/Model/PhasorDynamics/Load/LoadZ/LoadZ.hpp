#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class LoadZInternalVariables : size_t
    {
      IR,
      II,
    };

    enum class LoadZExternalVariables : size_t
    {
      VR,
      VI,
    };

    enum class LoadZCouplingTerms : size_t
    {
      IR,
      II,
    };

    /*!
     * @brief Implementation of a constant load.
     *
     */
    template <typename scalar_type, typename index_type>
    class LoadZ : public Component<scalar_type, index_type>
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
      using ModelDataT = typename LoadZData<RealT, IdxT>::View;
      using MonitorT   = Model::VariableMonitor<LoadZ, LoadZData>;

      static constexpr auto Y_IR = static_cast<size_t>(LoadZInternalVariables::IR);
      static constexpr auto Y_II = static_cast<size_t>(LoadZInternalVariables::II);

      static constexpr auto VR = static_cast<size_t>(LoadZExternalVariables::VR);
      static constexpr auto VI = static_cast<size_t>(LoadZExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(LoadZCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(LoadZCouplingTerms::II);

    public:
      static constexpr const auto& manifest = LOADZ_MANIFEST;

      explicit LoadZ(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      virtual ~LoadZ();

      virtual int setGridKitComponentID(IdxT) override final;
      int         setIndices() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT) override final;
      void        gather() override final;
      int         evaluateResidual() override final;
      void        scatter() override final;
      virtual int evaluateJacobian() override final;

      Model::ConfigurationChecks verify() const override final
      {
        Model::ConfigurationChecks checks("LoadZ");
        bus_ports_.verify(checks, this->parent_);
        return checks;
      }

    public:
      void setR(RealT R)
      {
        R_ = R;
        setDerivedParams();
      }

      void setX(RealT X)
      {
        X_ = X;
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
      RealT                               R_{0.1};
      RealT                               X_{0.01};

      /* Derived parameters */
      RealT b_;
      RealT g_;

      std::unique_ptr<MonitorT> monitor_;
      bool                      in_service_{true};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
