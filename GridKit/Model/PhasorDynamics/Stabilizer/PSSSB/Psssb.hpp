/**
 * @file Psssb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSSSB stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSB/PsssbData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Stabilizer
    {
      /// Internal variables of a `Psssb`.
      enum class PsssbInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First speed washout state
        X2,  ///< \f$x_2\f$ Second speed washout state
        X3,  ///< \f$x_3\f$ Speed transducer state
        X4,  ///< \f$x_4\f$ First power washout state (component base)
        X5,  ///< \f$x_5\f$ Second power washout state (component base)
        X6,  ///< \f$x_6\f$ Power transducer state
        X7,  ///< \f$x_7\f$ First lead-lag state
        X8,  ///< \f$x_8\f$ Second lead-lag state
        X9,  ///< \f$x_9\f$ Ramp-tracking filter state 1
        X10, ///< \f$x_{10}\f$ Ramp-tracking filter state 2
        X11, ///< \f$x_{11}\f$ Ramp-tracking filter state 3
        X12, ///< \f$x_{12}\f$ Ramp-tracking filter state 4
        X13, ///< \f$x_{13}\f$ Ramp-tracking filter state 5
        X14, ///< \f$x_{14}\f$ Ramp-tracking filter state 6
        X15, ///< \f$x_{15}\f$ Ramp-tracking filter state 7
        X16, ///< \f$x_{16}\f$ Ramp-tracking filter state 8
        X17, ///< \f$x_{17}\f$ Ramp-tracking filter state 9
        X18, ///< \f$x_{18}\f$ Ramp-tracking filter state 10
        X19, ///< \f$x_{19}\f$ Voltage boost lag state
        X20, ///< \f$x_{20}\f$ Voltage boost washout state
        VRT, ///< \f$V_\mathrm{RT}\f$ Ramp-tracking filter output
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `Psssb`.
      enum class PsssbExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        BOOST, ///< \f$u_B\f$ Voltage boost switch position
      };

      /**
       * @brief IEEE PSS2A stabilizer model with voltage boost and voltage cutoff.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Psssb : public Component<scalar_type, index_type>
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
        using ModelDataT   = PsssbData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Psssb, PsssbData>;

      public:
        explicit Psssb(const ModelDataT& data);
        ~Psssb();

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

        /// Lead-to-lag ratio of a ramp-tracking filter stage.
        RealT rampRatio(IdxT stage) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  M_{5};
        IdxT  N_{1};
        RealT Tw1_{static_cast<RealT>(10.0)};
        RealT Tw2_{static_cast<RealT>(10.0)};
        RealT Tw3_{static_cast<RealT>(10.0)};
        RealT Tw4_{ZERO<RealT>};
        RealT T6_{ZERO<RealT>};
        RealT T7_{static_cast<RealT>(10.0)};
        RealT Ks2_{ONE<RealT>};
        RealT Ks3_{ONE<RealT>};
        RealT Ks4_{ONE<RealT>};
        RealT T8_{static_cast<RealT>(0.5)};
        RealT T9_{static_cast<RealT>(0.1)};
        RealT Ks1_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(0.15)};
        RealT T2_{static_cast<RealT>(0.025)};
        RealT T3_{static_cast<RealT>(0.15)};
        RealT T4_{static_cast<RealT>(0.025)};
        RealT Vstmax_{static_cast<RealT>(0.1)};
        RealT Vstmin_{static_cast<RealT>(-0.1)};
        bool  Sw1_{false};
        RealT Td1_{static_cast<RealT>(0.1)};
        RealT Td2_{static_cast<RealT>(10.0)};
        RealT Vtl_{static_cast<RealT>(0.1)};
        RealT Vk_{static_cast<RealT>(0.1)};
        RealT Vcutoff_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT tw1_on_{ZERO<RealT>};
        RealT tw2_on_{ZERO<RealT>};
        RealT tw3_on_{ZERO<RealT>};
        RealT tw4_on_{ZERO<RealT>};
        RealT R1_{ZERO<RealT>};
        RealT R2_{ZERO<RealT>};
        RealT R3_{ZERO<RealT>};
        RealT R4_{ZERO<RealT>};
        RealT R5_{ZERO<RealT>};
        RealT R6_{ZERO<RealT>};
        RealT R7_{ZERO<RealT>};
        RealT R8_{ZERO<RealT>};
        RealT R9_{ZERO<RealT>};
        RealT R10_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
        RealT tb_on_{ZERO<RealT>};
        RealT cut_on_{ZERO<RealT>};
        RealT Vto_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT boost_set_{ONE<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
