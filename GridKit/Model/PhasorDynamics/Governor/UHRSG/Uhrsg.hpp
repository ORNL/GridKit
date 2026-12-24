/**
 * @file Uhrsg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UHRSG governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UHRSG/UhrsgData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Governor
    {
      /// Internal variables of a `Uhrsg`.
      enum class UhrsgInternalVariables : size_t
      {
        XT,    ///< \f$x_\mathrm{T}\f$ Steam turbine lead-lag state (component base)
        VALVE, ///< \f$v\f$ Steam valve position
        PD,    ///< \f$P_\mathrm{d}\f$ Drum pressure
        XI,    ///< \f$x_\mathrm{I}\f$ Pressure controller integral
        PGAS,  ///< \f$P_\mathrm{gt}\f$ Gas turbine power
        PT,    ///< \f$P_\mathrm{t}\f$ Throttle pressure
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Uhrsg`.
      enum class UhrsgExternalVariables : size_t
      {
        PSOURCE1, ///< \f$P_\mathrm{s}^{(1)}\f$ Mechanical power of source generator 1 on system base
        PSOURCE2, ///< \f$P_\mathrm{s}^{(2)}\f$ Mechanical power of source generator 2 on system base
        PSOURCE3, ///< \f$P_\mathrm{s}^{(3)}\f$ Mechanical power of source generator 3 on system base
        PSOURCE4, ///< \f$P_\mathrm{s}^{(4)}\f$ Mechanical power of source generator 4 on system base
        PSOURCE5, ///< \f$P_\mathrm{s}^{(5)}\f$ Mechanical power of source generator 5 on system base
        PSOURCE6, ///< \f$P_\mathrm{s}^{(6)}\f$ Mechanical power of source generator 6 on system base
        PAUX,     ///< \f$P^\mathrm{aux}\f$ Auxiliary pressure signal on system base
      };

      /**
       * @brief CIGRE 238 heat recovery steam generator and steam turbine model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uhrsg : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = UhrsgData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uhrsg, UhrsgData>;

      public:
        explicit Uhrsg(const ModelDataT& data);
        ~Uhrsg();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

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
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Evaluate the heat curve of the gas turbine power.
        __attribute__((always_inline)) inline ScalarT exhaustHeat(ScalarT power) const;

        /// Pressure error at which the controller rests a given distance below full opening.
        RealT pressureMargin(RealT shortfall) const;

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Pgt1_{ZERO<RealT>};
        RealT Qgt1_{ZERO<RealT>};
        RealT Pgt2_{ZERO<RealT>};
        RealT Qgt2_{ZERO<RealT>};
        RealT Pgt3_{ZERO<RealT>};
        RealT Qgt3_{ZERO<RealT>};
        RealT Pgt4_{ZERO<RealT>};
        RealT Qgt4_{ZERO<RealT>};
        RealT Pgt5_{ZERO<RealT>};
        RealT Qgt5_{ZERO<RealT>};
        RealT Pgt6_{ZERO<RealT>};
        RealT Qgt6_{ZERO<RealT>};
        RealT Pgt7_{ZERO<RealT>};
        RealT Qgt7_{ZERO<RealT>};
        RealT Tdrum_{static_cast<RealT>(300.0)};
        RealT Km_{static_cast<RealT>(0.15)};
        RealT Tv_{static_cast<RealT>(0.5)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{static_cast<RealT>(2.0)};
        RealT Tn_{static_cast<RealT>(3.0)};
        RealT Td_{static_cast<RealT>(10.0)};
        RealT Qs_{ZERO<RealT>};
        RealT Bv_{ZERO<RealT>};
        RealT Pref_{static_cast<RealT>(0.5)};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT curve_on_{ZERO<RealT>};
        RealT gas_scale_{ZERO<RealT>};
        RealT qimb_{ZERO<RealT>};
        RealT psource1_on_{ZERO<RealT>};
        RealT psource2_on_{ZERO<RealT>};
        RealT psource3_on_{ZERO<RealT>};
        RealT psource4_on_{ZERO<RealT>};
        RealT psource5_on_{ZERO<RealT>};
        RealT psource6_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT psource1_set_{ZERO<RealT>};
        ScalarT psource2_set_{ZERO<RealT>};
        ScalarT psource3_set_{ZERO<RealT>};
        ScalarT psource4_set_{ZERO<RealT>};
        ScalarT psource5_set_{ZERO<RealT>};
        ScalarT psource6_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
