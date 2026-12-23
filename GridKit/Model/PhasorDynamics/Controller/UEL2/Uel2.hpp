/**
 * @file Uel2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UEL2 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2/Uel2Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Uel2`.
      enum class Uel2InternalVariables : size_t
      {
        XUI,  ///< \f$x_\mathrm{UI}\f$ PI controller integral state
        X1,   ///< \f$x_1\f$ First lead-lag state
        X2,   ///< \f$x_2\f$ Second lead-lag state
        QTF,  ///< \f$Q_\mathrm{TF}\f$ Filtered reactive power (component base)
        VTF,  ///< \f$V_\mathrm{TF}\f$ Filtered terminal voltage
        PN,   ///< \f$P_\mathrm{n}\f$ Filtered normalized active power (component base)
        XFB,  ///< \f$x_\mathrm{FB}\f$ Filtered regulator feedback
        PABS, ///< \f$P_\mathrm{abs}\f$ Magnitude of the normalized active power (component base)
        QN,   ///< \f$Q_\mathrm{n}\f$ Normalized reactive-power limit (component base)
        EU,   ///< \f$e_U\f$ Limiter error
        VUI,  ///< \f$V_\mathrm{UI}\f$ Limited PI controller output
        VUEL, ///< \f$V_\mathrm{uel}\f$ Limiter output
      };

      /// External signal variables of a `Uel2`.
      enum class Uel2ExternalVariables : size_t
      {
        IR,  ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,  ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VF,  ///< \f$V_F\f$ Excitation-system stabilizer signal
        VFB, ///< \f$V_\mathrm{FB}\f$ Regulator feedback signal
      };

      /**
       * @brief IEEE UEL2 under-excitation limiter model with a multi-segment characteristic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uel2 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Uel2Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uel2, Uel2Data>;

      public:
        explicit Uel2(const ModelDataT& data);
        ~Uel2();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Reactive-power limit of the characteristic.
        __attribute__((always_inline)) inline ScalarT limitCurve(ScalarT power) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  K1_{2};
        IdxT  K2_{2};
        IdxT  Qquad_{0};
        RealT Tuv_{static_cast<RealT>(5.0)};
        RealT Tup_{static_cast<RealT>(5.0)};
        RealT Tuq_{ZERO<RealT>};
        RealT Kui_{static_cast<RealT>(0.5)};
        RealT Kul_{static_cast<RealT>(0.8)};
        RealT Vuimax_{static_cast<RealT>(0.25)};
        RealT Vuimin_{ZERO<RealT>};
        RealT Kuf_{ZERO<RealT>};
        RealT Kfb_{ZERO<RealT>};
        RealT TuL_{ZERO<RealT>};
        RealT Tu1_{ZERO<RealT>};
        RealT Tu2_{ZERO<RealT>};
        RealT Tu3_{ZERO<RealT>};
        RealT Tu4_{ZERO<RealT>};
        RealT P0_{ZERO<RealT>};
        RealT Q0_{static_cast<RealT>(-0.31)};
        RealT P1_{static_cast<RealT>(0.3)};
        RealT Q1_{static_cast<RealT>(-0.31)};
        RealT P2_{static_cast<RealT>(0.6)};
        RealT Q2_{static_cast<RealT>(-0.28)};
        RealT P3_{static_cast<RealT>(0.9)};
        RealT Q3_{static_cast<RealT>(-0.21)};
        RealT P4_{static_cast<RealT>(1.02)};
        RealT Q4_{ZERO<RealT>};
        RealT P5_{ZERO<RealT>};
        RealT Q5_{ZERO<RealT>};
        RealT P6_{ZERO<RealT>};
        RealT Q6_{ZERO<RealT>};
        RealT P7_{ZERO<RealT>};
        RealT Q7_{ZERO<RealT>};
        RealT P8_{ZERO<RealT>};
        RealT Q8_{ZERO<RealT>};
        RealT P9_{ZERO<RealT>};
        RealT Q9_{ZERO<RealT>};
        RealT P10_{ZERO<RealT>};
        RealT Q10_{ZERO<RealT>};
        RealT VULmax_{static_cast<RealT>(0.25)};
        RealT VULmin_{static_cast<RealT>(-0.25)};

        /// Derived from the parameters and the initial operating point
        RealT umin_{ZERO<RealT>};
        RealT k11_{ZERO<RealT>};
        RealT k12_{ZERO<RealT>};
        RealT k21_{ZERO<RealT>};
        RealT k22_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT vf_set_{ZERO<RealT>};
        ScalarT vfb_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
