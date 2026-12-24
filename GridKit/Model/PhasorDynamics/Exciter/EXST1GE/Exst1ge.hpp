/**
 * @file Exst1ge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXST1GE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1GE/Exst1geData.hpp>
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

    namespace Exciter
    {
      /// Internal variables of a `Exst1ge`.
      enum class Exst1geInternalVariables : size_t
      {
        VA,   ///< \f$V_A\f$ Voltage-regulator output
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ First lead-lag state
        XF,   ///< \f$x_F\f$ Rate feedback state
        XLL1, ///< \f$x_\mathrm{LL1}\f$ Second lead-lag state
        VI,   ///< \f$V_I\f$ Limited voltage error
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Exst1ge`.
      enum class Exst1geExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
      };

      /**
       * @brief IEEE type ST1 potential-source static excitation-system model, PSLF form.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exst1ge : public Component<scalar_type, index_type>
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
        using ModelDataT   = Exst1geData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exst1ge, Exst1geData>;

      public:
        explicit Exst1ge(const ModelDataT& data);
        ~Exst1ge();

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

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Tr_{static_cast<RealT>(0.01)};
        RealT ViMax_{static_cast<RealT>(0.2)};
        RealT ViMin_{static_cast<RealT>(-0.2)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(6.43)};
        RealT Vrmin_{static_cast<RealT>(-6.0)};
        RealT Kc_{static_cast<RealT>(0.038)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Tc1_{ONE<RealT>};
        RealT Tb1_{ONE<RealT>};
        RealT VaMax_{static_cast<RealT>(10.0)};
        RealT VaMin_{static_cast<RealT>(-10.0)};
        RealT Xe_{static_cast<RealT>(0.04)};
        RealT Ilr_{static_cast<RealT>(4.4)};
        RealT Klr_{static_cast<RealT>(4.54)};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ifd_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
