/**
 * @file Branch.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class BranchInternalVariables : size_t
    {
    };

    enum class BranchExternalVariables : size_t
    {
      TRIP1,
      TRIP2,
      VR1,
      VI1,
      VR2,
      VI2,
    };

    enum class BranchCouplingTerms : size_t
    {
      IR1,
      II1,
      IR2,
      II2,
    };

    /**
     * @brief Implementation of a line or off-nominal transformer branch between two buses.
     *
     * The model is implemented in Cartesian coordinates. Positive current
     * direction is into the buses.
     *
     */
    template <typename scalar_type, typename index_type>
    class Branch : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::gridkit_component_id_;
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::in_service_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename BranchData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Branch, BranchData>;

      static constexpr auto TRIP1 = static_cast<size_t>(BranchExternalVariables::TRIP1);
      static constexpr auto TRIP2 = static_cast<size_t>(BranchExternalVariables::TRIP2);
      static constexpr auto VR1   = static_cast<size_t>(BranchExternalVariables::VR1);
      static constexpr auto VI1   = static_cast<size_t>(BranchExternalVariables::VI1);
      static constexpr auto VR2   = static_cast<size_t>(BranchExternalVariables::VR2);
      static constexpr auto VI2   = static_cast<size_t>(BranchExternalVariables::VI2);

      static constexpr auto IR1 = static_cast<size_t>(BranchCouplingTerms::IR1);
      static constexpr auto II1 = static_cast<size_t>(BranchCouplingTerms::II1);
      static constexpr auto IR2 = static_cast<size_t>(BranchCouplingTerms::IR2);
      static constexpr auto II2 = static_cast<size_t>(BranchCouplingTerms::II2);

    public:
      static constexpr const auto& manifest = BRANCH_MANIFEST;

      explicit Branch(const ModelDataT& data);

      BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
      {
        return bus_ports_;
      }

      const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
      {
        return bus_ports_;
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      virtual ~Branch();

      virtual int setGridKitComponentID(IdxT) override final;
      int         allocate() override final;
      int         setIndices() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      void        gather() override final;
      int         evaluateResidual() override final;
      void        scatter() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verify() const override final;

      int setInService(bool in_service);

      void setR(RealT R)
      {
        R_ = R;
        setDerivedParameters();
      }

      void setX(RealT X)
      {
        X_ = X;
        setDerivedParameters();
      }

      void setG(RealT G)
      {
        G_ = G;
        setDerivedParameters();
      }

      void setB(RealT B)
      {
        B_ = B;
        setDerivedParameters();
      }

      void setTap(RealT tap)
      {
        tap_ = tap;
        setDerivedParameters();
      }

      void setPhase(RealT phase)
      {
        phase_ = phase;
        setDerivedParameters();
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      IdxT num_current_entries_{0};

      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParameters();
      void readTerminalInputs(ScalarT* w) const;

    public:
      __attribute__((always_inline)) inline int evaluateCouplingResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
      SignalPortsT                        ports_;
      RealT                               R_{0.0};
      RealT                               X_{0.01};
      RealT                               G_{0.0};
      RealT                               B_{0.0};
      RealT                               Gmag_{0.0};
      RealT                               Bmag_{0.0};
      RealT                               tap_{1.0};
      RealT                               phase_{0.0};
      RealT                               trip1_{0.0};
      RealT                               trip2_{0.0};
      IdxT                                bus1_id_{0};
      IdxT                                bus2_id_{0};

      RealT g11_{0.0};
      RealT b11_{0.0};
      RealT g12_{0.0};
      RealT b12_{0.0};
      RealT g21_{0.0};
      RealT b21_{0.0};
      RealT g22_{0.0};
      RealT b22_{0.0};

      // Admittance seen from the connected end with the other end open.
      RealT g1o_{0.0};
      RealT b1o_{0.0};
      RealT g2o_{0.0};
      RealT b2o_{0.0};

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
