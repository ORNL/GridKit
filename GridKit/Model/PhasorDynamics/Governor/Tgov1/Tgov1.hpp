/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Declaration of the TGOV1 turbine-governor model.
 *
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    class SteadyStateLayout;

    namespace Governor
    {
      /// Internal variables of a `Tgov1`
      enum class Tgov1InternalVariables : size_t
      {
        XTURB, ///< \f$x_{\mathrm{turb}}\f$ Turbine lead-lag state
        PV,    ///< \f$P_v\f$ Valve position
        PM,    ///< \f$P_m\f$ Mechanical-power output
      };

      /// External variables of a `Tgov1`
      enum class Tgov1ExternalVariables : size_t
      {
        DELTAOMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,       ///< \f$P_\mathrm{ref}\f$ Governor reference
      };

      enum class Tgov1SteadyStateEquations : size_t
      {
        DROOP,
      };

      template <typename scalar_type, typename index_type>
      class Tgov1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::allocated_;

      private:
        using ScalarT        = scalar_type;
        using IdxT           = index_type;
        using RealT          = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT     = Tgov1Data<RealT, IdxT>;
        using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
        using SignalNodeT    = SignalNodeSetT::SignalNodeT;
        using SignalPortsT   = SignalPorts<ScalarT, ModelDataT>;

      public:
        __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
        bool validSteadyState(const ScalarT*, const ScalarT*, const ScalarT*) const;

        Tgov1(const ModelDataT& data);
        ~Tgov1() = default;

        int setGridKitComponentID(IdxT) override final;
        int allocate() override final;
        int initialize() override final;

        template <class ValueT>
        ValueT valvePosition(ValueT pmech, ValueT speed) const
        {
          return this->toComponentBase(pmech) + Dt_ * speed;
        }

        template <class ValueT>
        ValueT referencePower(ValueT valve, ValueT speed) const
        {
          return this->toSystemBase(speed + R_ * valve);
        }

        bool validValvePosition(RealT valve) const;
        void setInitialValues(const ModelDataT& data);
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT) override final;
        int  evaluateResidual() override final;

        Model::ConfigurationChecks verifyParameters() const;
        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        // Still to be implemented
        int evaluateJacobian() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

      public:
        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        RealT speed_{};
        RealT pmech_{};
        // Input parameters
        RealT Trate_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Pvmin_{ZERO<RealT>};
        RealT Pvmax_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT T2_{static_cast<RealT>(2.5)};
        RealT T3_{static_cast<RealT>(7.5)};
        RealT Dt_{ZERO<RealT>};

        // Input States (which can be parameters)
        ScalarT pref_set_{0};

        // Component ports
        SignalPortsT ports_;

        // Parameter initialization function
        void initializeParameters(const ModelDataT& data);
        void setDerivedParams();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();
      };

    } // namespace Governor

    void bindSteadyState(SteadyStateLayout& layout, Governor::Tgov1<double, size_t>& model, const Governor::Tgov1Data<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
