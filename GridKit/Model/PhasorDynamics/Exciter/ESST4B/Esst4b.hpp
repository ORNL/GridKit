/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST4B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4bData.hpp>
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
      /// Internal variables of a `Esst4b`.
      enum class Esst4bInternalVariables : size_t
      {
        XM,  ///< \f$x_M\f$ Inner regulator integral state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VA,  ///< \f$V_A\f$ Lagged outer regulator output
        XR,  ///< \f$x_R\f$ Outer regulator integral state
        VR,  ///< \f$V_R\f$ Limited outer regulator output
        VG,  ///< \f$V_G\f$ Limited field-voltage feedback
        VM,  ///< \f$V_M\f$ Limited inner regulator output
        VLV, ///< \f$V_\mathrm{lv}\f$ Low-value gate output
        VE,  ///< \f$V_E\f$ Source voltage magnitude
        IN,  ///< \f$I_N\f$ Normalized rectifier loading current
        FEX, ///< \f$F_\mathrm{ex}\f$ Rectifier loading factor
        VB,  ///< \f$V_B\f$ Rectified source voltage
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Esst4b`.
      enum class Esst4bExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
      };

      /**
       * @brief IEEE ST4B static excitation-system model with outer and inner proportional-integral regulators.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esst4b : public Component<scalar_type, index_type>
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
        using ModelDataT   = Esst4bData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esst4b, Esst4bData>;

      public:
        explicit Esst4b(const ModelDataT& data);
        ~Esst4b();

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

        /// Rectifier loading factor.
        static __attribute__((always_inline)) inline ScalarT rectifier(ScalarT in);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(10.75)};
        RealT Kir_{static_cast<RealT>(10.75)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.87)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Kpm_{ONE<RealT>};
        RealT Kim_{ZERO<RealT>};
        RealT VmMax_{static_cast<RealT>(99.0)};
        RealT VmMin_{static_cast<RealT>(-99.0)};
        RealT Kg_{ZERO<RealT>};
        RealT Kp_{static_cast<RealT>(9.3)};
        RealT Ki_{ZERO<RealT>};
        RealT VbMax_{static_cast<RealT>(11.63)};
        RealT Kc_{static_cast<RealT>(0.113)};
        RealT Xl_{static_cast<RealT>(0.124)};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT VgMax_{static_cast<RealT>(999.0)};

        /// Derived from the parameters and the initial operating point
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT ifd_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
