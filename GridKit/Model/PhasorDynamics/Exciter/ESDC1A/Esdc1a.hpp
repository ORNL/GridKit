/**
 * @file Esdc1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESDC1A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalConnector;

    namespace Exciter
    {
      /// Internal variables of an `Esdc1a`.
      enum class Esdc1aInternalVariables : size_t
      {
        EFDP, ///< \f$E_{\mathrm{fd}}'\f$ Differential exciter field-voltage state [p.u.]
        VC,   ///< \f$V_C\f$ Differential filtered terminal-voltage magnitude [p.u.]
        VR,   ///< \f$V_R\f$ Differential voltage-regulator output [p.u.]
        VF,   ///< \f$V_F\f$ Differential stabilizing feedback state [p.u.]
        XLL,  ///< \f$x_{\mathrm{LL}}\f$ Differential input lead-lag denominator state [p.u.]
        EV,   ///< \f$e_V\f$ Algebraic voltage-error summing output [p.u.]
        VLL,  ///< \f$V_{\mathrm{LL}}\f$ Algebraic input lead-lag output [p.u.]
        VHV,  ///< \f$V_{\mathrm{HV}}\f$ Algebraic high-value gate output [p.u.]
        SE,   ///< \f$s_e\f$ Scaled-quadratic saturation contribution [p.u.]
        VFE,  ///< \f$V_{\mathrm{FE}}\f$ Algebraic exciter feedback drive [p.u.]
      };

      /// External signal variables read or initialized by an `Esdc1a`.
      enum class Esdc1aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Known machine speed deviation [p.u.]
        VREF,  ///< \f$V_{\mathrm{ref}}\f$ Unknown voltage-control reference [p.u.]
        VS,    ///< \f$V_S\f$ Known stabilizer input signal [p.u.]
        VUEL,  ///< \f$V_{\mathrm{UEL}}\f$ Known under-excitation limiter input [p.u.]
        VREAL, ///< Real bus voltage
        VIMAG, ///< Imaginary bus voltage
      };

      enum class Esdc1aCouplingTerms : size_t
      {
        EFD, ///< \f$E_{\mathrm{fd}}\f$ Algebraic field-voltage output [p.u.]
      };

      /**
       * @brief IEEE DC1A excitation-system model (ESDC1A).
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esdc1a : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using SignalT             = Signals::SignalConnector<ScalarT, IdxT>;
        using ModelDataT          = Esdc1aData<RealT, IdxT>;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT            = Model::VariableMonitor<Esdc1a, Esdc1aData>;

        static constexpr auto EFDP = static_cast<size_t>(Esdc1aInternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(Esdc1aInternalVariables::VC);
        static constexpr auto VR   = static_cast<size_t>(Esdc1aInternalVariables::VR);
        static constexpr auto VF   = static_cast<size_t>(Esdc1aInternalVariables::VF);
        static constexpr auto XLL  = static_cast<size_t>(Esdc1aInternalVariables::XLL);
        static constexpr auto EV   = static_cast<size_t>(Esdc1aInternalVariables::EV);
        static constexpr auto VLL  = static_cast<size_t>(Esdc1aInternalVariables::VLL);
        static constexpr auto VHV  = static_cast<size_t>(Esdc1aInternalVariables::VHV);
        static constexpr auto SE   = static_cast<size_t>(Esdc1aInternalVariables::SE);
        static constexpr auto VFE  = static_cast<size_t>(Esdc1aInternalVariables::VFE);

        static constexpr auto OMEGA = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esdc1aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esdc1aExternalVariables::VUEL);
        static constexpr auto VREAL = static_cast<size_t>(Esdc1aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esdc1aExternalVariables::VIMAG);

        static constexpr auto EFD = static_cast<size_t>(Esdc1aCouplingTerms::EFD);

      public:
        explicit Esdc1a(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~Esdc1a();

        int  setGridKitComponentID(IdxT component_id) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        static __attribute__((always_inline)) inline ScalarT awmin(
            ScalarT x,
            ScalarT f,
            RealT   xmin);

        /// Recover the input that the smooth CommonMath ramp maps to a
        /// requested strictly positive output.
        RealT inverseRamp(RealT ramp_output) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(40.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT Ke_{static_cast<RealT>(0.1)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf1_{static_cast<RealT>(0.7)};
        bool  Spdmlt_{false};
        RealT E1_{static_cast<RealT>(2.8)};
        RealT Se1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(3.7)};
        RealT Se2_{static_cast<RealT>(0.33)};
        IdxT  UEL_{0};
        bool  exclim_{true};
        RealT spd_on_{0};
        RealT uel_on_{0};
        RealT lim_on_{1};
        RealT SA_{0};
        RealT SB_{0};
        RealT Ke_eff_{Ke_};

        ScalarT omega_set_{0};
        ScalarT vref_set_{0};
        ScalarT vs_set_{0};
        ScalarT vuel_set_{0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
