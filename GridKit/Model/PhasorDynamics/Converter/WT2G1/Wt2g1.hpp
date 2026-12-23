/**
 * @file Wt2g1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT2G1 induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1Data.hpp>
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

    namespace Converter
    {
      /// Internal variables of a `Wt2g1`.
      enum class Wt2g1InternalVariables : size_t
      {
        EPR, ///< \f$E'_r\f$ Transient voltage, real component
        EPI, ///< \f$E'_i\f$ Transient voltage, imaginary component
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External signal variables of a `Wt2g1`.
      enum class Wt2g1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        REXT,  ///< \f$R_\mathrm{ext}\f$ External rotor resistance
      };

      /**
       * @brief Wound-rotor induction generator model with external rotor resistance.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt2g1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::freq_system_base_;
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
        using ModelDataT   = Wt2g1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt2g1, Wt2g1Data>;

      public:
        explicit Wt2g1(const ModelDataT& data);
        ~Wt2g1();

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

        __attribute__((always_inline)) inline int evaluateBusResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Power reference of the power-slip curve.
        RealT powerSlip(RealT slip) const;

        ScalarT& Vr();
        ScalarT& Vi();
        ScalarT& Ir();
        ScalarT& Ii();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Xa_{static_cast<RealT>(0.1)};
        RealT Xm_{static_cast<RealT>(3.8)};
        RealT X1_{static_cast<RealT>(0.08)};
        RealT R_Rot_Mach_{static_cast<RealT>(0.01)};
        RealT R_Rot_Max_{static_cast<RealT>(0.11)};
        RealT E1_{ONE<RealT>};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT E2_{static_cast<RealT>(1.2)};
        RealT SE2_{static_cast<RealT>(0.18)};
        RealT Power_Ref_1_{ZERO<RealT>};
        RealT Power_Ref_2_{static_cast<RealT>(0.25)};
        RealT Power_Ref_3_{static_cast<RealT>(0.5)};
        RealT Power_Ref_4_{static_cast<RealT>(0.75)};
        RealT Power_Ref_5_{ONE<RealT>};
        RealT Slip_1_{ZERO<RealT>};
        RealT Slip_2_{static_cast<RealT>(0.005)};
        RealT Slip_3_{static_cast<RealT>(0.012)};
        RealT Slip_4_{static_cast<RealT>(0.025)};
        RealT Slip_5_{static_cast<RealT>(0.045)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Xr_{ZERO<RealT>};
        RealT Xp_{ZERO<RealT>};
        RealT dX_{ZERO<RealT>};
        RealT Bsh_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT rext_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
