/**
 * @file Uel1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UEL1 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1Data.hpp>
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
      /// Internal variables of a `Uel1`.
      enum class Uel1InternalVariables : size_t
      {
        XUI,  ///< \f$x_\mathrm{UI}\f$ PI controller integral state
        X1,   ///< \f$x_1\f$ First lead-lag state
        X2,   ///< \f$x_2\f$ Second lead-lag state
        EU,   ///< \f$e_U\f$ Limiter error
        VUI,  ///< \f$V_\mathrm{UI}\f$ Limited PI controller output
        VUEL, ///< \f$V_\mathrm{uel}\f$ Limiter output
      };

      /// External signal variables of a `Uel1`.
      enum class Uel1ExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VF, ///< \f$V_F\f$ Excitation-system stabilizer signal
      };

      /**
       * @brief IEEE UEL1 circular-characteristic under-excitation limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uel1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Uel1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uel1, Uel1Data>;

      public:
        explicit Uel1(const ModelDataT& data);
        ~Uel1();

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

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kur_{static_cast<RealT>(1.95)};
        RealT Kuc_{static_cast<RealT>(1.38)};
        RealT Kuf_{ZERO<RealT>};
        RealT Vurmax_{static_cast<RealT>(5.8)};
        RealT Vucmax_{static_cast<RealT>(5.8)};
        RealT Kui_{ZERO<RealT>};
        RealT Kul_{static_cast<RealT>(100.0)};
        RealT Vuimax_{static_cast<RealT>(18.0)};
        RealT Vuimin_{static_cast<RealT>(-18.0)};
        RealT Tu1_{ZERO<RealT>};
        RealT Tu2_{static_cast<RealT>(0.05)};
        RealT Tu3_{ZERO<RealT>};
        RealT Tu4_{ZERO<RealT>};
        RealT Vulmax_{static_cast<RealT>(18.0)};
        RealT Vulmin_{static_cast<RealT>(-18.0)};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT vf_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
