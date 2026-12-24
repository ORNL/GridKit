/**
 * @file Crcmgv.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CRCMGV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/CrcmgvData.hpp>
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

    namespace Governor
    {
      /// Internal variables of a `Crcmgv`.
      enum class CrcmgvInternalVariables : size_t
      {
        XW,      ///< \f$x_\omega^\mathrm{HP}\f$ High-pressure droop signal (component base)
        P3,      ///< \f$P_3^\mathrm{HP}\f$ High-pressure servo output (component base)
        P4,      ///< \f$P_4^\mathrm{HP}\f$ High-pressure steam chest power (component base)
        XT,      ///< \f$x_\mathrm{T}^\mathrm{HP}\f$ High-pressure turbine lead-lag state (component base)
        XWLP,    ///< \f$x_\omega^\mathrm{LP}\f$ Low-pressure droop signal
        P3LP,    ///< \f$P_3^\mathrm{LP}\f$ Low-pressure servo output
        P4LP,    ///< \f$P_4^\mathrm{LP}\f$ Low-pressure steam chest power
        XTLP,    ///< \f$x_\mathrm{T}^\mathrm{LP}\f$ Low-pressure turbine lead-lag state
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External signal variables of a `Crcmgv`.
      enum class CrcmgvExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega^\mathrm{HP}\f$ High-pressure machine speed deviation
        OMEGALP, ///< \f$\omega^\mathrm{LP}\f$ Low-pressure machine speed deviation
        PREF,    ///< \f$P^\mathrm{ref,HP}\f$ High-pressure power reference on system base
        PREFLP,  ///< \f$P^\mathrm{ref,LP}\f$ Low-pressure power reference on system base
      };

      /**
       * @brief Cross-compound turbine-governor model for a high- and a low-pressure machine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Crcmgv : public Component<scalar_type, index_type>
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
        using ModelDataT   = CrcmgvData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Crcmgv, CrcmgvData>;

      public:
        explicit Crcmgv(const ModelDataT& data);
        ~Crcmgv();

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

        RealT mva_{static_cast<RealT>(100.0)};
        RealT mvalp_{ZERO<RealT>};
        RealT PmaxHP_{ONE<RealT>};
        RealT RHP_{static_cast<RealT>(0.05)};
        RealT T1HP_{static_cast<RealT>(0.2)};
        RealT FHP_{static_cast<RealT>(0.3)};
        RealT T3HP_{static_cast<RealT>(0.1)};
        RealT T4HP_{static_cast<RealT>(0.3)};
        RealT T5HP_{static_cast<RealT>(8.0)};
        RealT DHHP_{ZERO<RealT>};
        RealT PmaxLP_{ONE<RealT>};
        RealT RLP_{static_cast<RealT>(0.05)};
        RealT T1LP_{static_cast<RealT>(0.2)};
        RealT FLP_{static_cast<RealT>(0.3)};
        RealT T3LP_{static_cast<RealT>(0.1)};
        RealT T4LP_{static_cast<RealT>(0.3)};
        RealT T5LP_{static_cast<RealT>(8.0)};
        RealT DHLP_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT scale_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT omegalp_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT preflp_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
