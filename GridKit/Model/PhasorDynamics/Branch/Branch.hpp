/**
 * @file Branch.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Declaration of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */
#pragma once

#include <array>

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    class SteadyStateLayout;

    enum class BranchSteadyStateEquations : size_t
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
      using Component<scalar_type, index_type>::nnz_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::alpha_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::wb_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::J_rows_buffer_;
      using Component<scalar_type, index_type>::J_cols_buffer_;
      using Component<scalar_type, index_type>::J_vals_buffer_;
      using Component<scalar_type, index_type>::variable_indices_;
      using Component<scalar_type, index_type>::residual_indices_;
      using Component<scalar_type, index_type>::allocated_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using BusT       = BusBase<ScalarT, IdxT>;
      using ModelDataT = BranchData<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<Branch, BranchData>;

    public:
      __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      Branch(BusT* bus1, BusT* bus2, const ModelDataT& data);
      virtual ~Branch();

      virtual int setGridKitComponentID(IdxT) override final;
      virtual int allocate() override final;
      virtual int initialize() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verifyParameters() const;
      Model::ConfigurationChecks         verify() const override final;

      SignalPorts<ScalarT, ModelDataT>& getPorts()
      {
        return ports_;
      }

      int  setSignalIndices() override final;
      bool validSteadyState(const ScalarT*, const ScalarT*, const ScalarT* ws) const;
      int  setInService(bool in_service);

      [[gnu::always_inline]] inline int evaluateBusResidual(
          const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      /// Current into each bus for the given terminal voltages, on system base.
      std::array<ScalarT, 4> terminalCurrents(ScalarT vr1, ScalarT vi1, ScalarT vr2, ScalarT vi2) const;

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

      void setG(RealT G)
      {
        G_ = G;
        setDerivedParams();
      }

      void setB(RealT B)
      {
        B_ = B;
        setDerivedParams();
      }

      void setTap(RealT tap)
      {
        tap_ = tap;
        setDerivedParams();
      }

      void setPhase(RealT phase)
      {
        phase_ = phase;
        setDerivedParams();
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();
      void setDerivedParams();

      template <class ValueT>
      struct Admittance
      {
        ValueT g11, b11, g12, b12, g21, b21, g22, b22;
      };

      bool                   controlled() const;
      std::array<ScalarT, 2> signalValues() const;

      template <class ValueT>
      [[gnu::always_inline]] inline Admittance<ValueT> admittance(ValueT tap, ValueT phase) const;

      template <class ValueT>
      [[gnu::always_inline]] static inline std::array<ScalarT, 4> terminalCurrents(
          ScalarT vr1, ScalarT vi1, ScalarT vr2, ScalarT vi2, const Admittance<ValueT>& Y);

      static __attribute__((always_inline)) inline void evaluateAdmittanceBlock(const RealT    G,
                                                                                const RealT    B,
                                                                                const ScalarT* wb,
                                                                                ScalarT*       h);

      ScalarT& Vr1()
      {
        return bus1_->Vr();
      }

      ScalarT& Vi1()
      {
        return bus1_->Vi();
      }

      ScalarT& Ir1()
      {
        return bus1_->Ir();
      }

      ScalarT& Ii1()
      {
        return bus1_->Ii();
      }

      ScalarT& Vr2()
      {
        return bus2_->Vr();
      }

      ScalarT& Vi2()
      {
        return bus2_->Vi();
      }

      ScalarT& Ir2()
      {
        return bus2_->Ir();
      }

      ScalarT& Ii2()
      {
        return bus2_->Ii();
      }

    public:
      __attribute__((always_inline)) inline int evaluateBusResidual11(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateBusResidual12(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateBusResidual21(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
      __attribute__((always_inline)) inline int evaluateBusResidual22(
          const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

    private:
      BusT* bus1_;
      BusT* bus2_;
      RealT R_{0.0};
      RealT X_{0.01};
      RealT G_{0.0};
      RealT B_{0.0};
      RealT Gmag_{0.0};
      RealT Bmag_{0.0};
      RealT tap_{1.0};
      RealT phase_{0.0};
      RealT in_service_{1.0}; ///< 1 in service, 0 out of service
      IdxT  bus1_id_{0};
      IdxT  bus2_id_{0};

      RealT                            g_br_{}, b_br_{};
      Admittance<RealT>                fixed_{};
      SignalPorts<ScalarT, ModelDataT> ports_;

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };

    void bindSteadyState(SteadyStateLayout& layout, Branch<double, size_t>& model, const BranchData<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
