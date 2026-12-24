/**
 * @file Wtgwgoa.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGWGOA controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/WtgwgoaData.hpp>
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
      /// Internal variables of a `Wtgwgoa`.
      enum class WtgwgoaInternalVariables : size_t
      {
        VTF,  ///< \f$V_\mathrm{tfilt}\f$ Filtered terminal voltage
        XT,   ///< \f$x_T\f$ Time since the voltage recovered
        PW,   ///< \f$P_\mathrm{wgo}\f$ Reference of the weak grid option (component base)
        PREF, ///< \f$P_\mathrm{ref}\f$ Active-power reference (system base)
      };

      /// External signal variables of a `Wtgwgoa`.
      enum class WtgwgoaExternalVariables : size_t
      {
        PREF0, ///< \f$P_\mathrm{ref0}\f$ Active-power reference of the plant on system base
      };

      /**
       * @brief WECC weak grid option model for the active-power reference of a wind plant.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgwgoa : public Component<scalar_type, index_type>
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
        using ModelDataT   = WtgwgoaData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgwgoa, WtgwgoaData>;

      public:
        explicit Wtgwgoa(const ModelDataT& data);
        ~Wtgwgoa();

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
        RealT Vwgo_{static_cast<RealT>(0.8)};
        RealT Pwgo1_{static_cast<RealT>(0.2)};
        RealT rpw1_{ONE<RealT>};
        RealT Pwgo2_{static_cast<RealT>(0.5)};
        RealT rpw2_{static_cast<RealT>(0.5)};
        RealT Thold_{ONE<RealT>};
        RealT eps_{static_cast<RealT>(0.02)};
        RealT Tfltr_{static_cast<RealT>(0.02)};

        /// Derived from the parameters and the initial operating point
        RealT T1_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT Pend_{ZERO<RealT>};
        RealT Tend_{ZERO<RealT>};
        RealT Trest_{ZERO<RealT>};
        RealT Tau_{ZERO<RealT>};
        RealT sharp_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pref0_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
