/**
 * @file Ieeest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEST Power System Stabilizer.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of `Ieeest`
      enum class IeeestInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Notch-filter signal state
        X2,  ///< \f$x_2\f$ First derivative of the filtered signal
        X3,  ///< \f$x_3\f$ Second derivative of the filtered signal
        X4,  ///< \f$x_4\f$ Third derivative of the filtered signal
        X5,  ///< \f$x_5\f$ Lead-lag 1 state
        X6,  ///< \f$x_6\f$ Lead-lag 2 state
        X7,  ///< \f$x_7\f$ Washout state
        V4,  ///< \f$v_4\f$ Notch-filter output
        V5,  ///< \f$v_5\f$ Lead-lag 1 output
        V6,  ///< \f$v_6\f$ Lead-lag 2 output
        V7,  ///< \f$v_7\f$ Unlimited stabilizer signal
        VSS, ///< \f$V_{\mathrm{ss}}\f$ Limited stabilizer signal and model output
      };

      /// External variables of an `Ieeest`.
      enum class IeeestExternalVariables : size_t
      {
        U, ///< \f$u\f$ Stabilizer input signal
      };

      /// Derived constants of `Ieeest`
      enum class IeeestDerivedParameters : size_t
      {
        a1,              ///< \f$a_1\f$ Notch-filter denominator coefficient
        a2,              ///< \f$a_2\f$ Notch-filter denominator coefficient
        a3,              ///< \f$a_3\f$ Notch-filter denominator coefficient
        a4,              ///< \f$a_4\f$ Notch-filter denominator coefficient
        use_notch,       ///< One unless the notch filter is bypassed
        bypass_notch,    ///< One when the notch filter is bypassed
        use_4th_order,   ///< One for a notch filter of order four
        use_3rd_order,   ///< One for a notch filter of order three
        use_2nd_order,   ///< One for a notch filter of order two
        safe_inv_a4,     ///< \f$1/a_4\f$, or zero for a lower order
        safe_inv_a3,     ///< \f$1/a_3\f$, or zero for another order
        safe_inv_a2,     ///< \f$1/a_2\f$, or zero for another order
        use_T2_block,    ///< One unless lead-lag 1 is bypassed
        bypass_T2_block, ///< One when lead-lag 1 is bypassed
        use_T4_block,    ///< One unless lead-lag 2 is bypassed
        bypass_T4_block, ///< One when lead-lag 2 is bypassed
        use_T6_block,    ///< One unless the washout is bypassed
        bypass_T6_block, ///< One when the washout is bypassed
      };

      template <typename scalar_type, typename index_type>
      class Ieeest final : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::p_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::allocated_;

      public:
        using ComponentT         = Component<scalar_type, index_type>;
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = IeeestData<RealT, IdxT>;
        using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Ieeest, IeeestData>;
        using InternalVariablesT = IeeestInternalVariables;
        using DerivedParametersT = IeeestDerivedParameters;

        Ieeest(const ModelDataT& data);
        ~Ieeest();

        int setGridKitComponentID(IdxT) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateParameterJacobian() override final;
        int evaluateHessian() override final;

        __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            const ScalarT* p,
            ScalarT*       f) const override final;

      private:
        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
      };

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
