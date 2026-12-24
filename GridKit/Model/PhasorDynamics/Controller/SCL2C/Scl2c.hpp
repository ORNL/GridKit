/**
 * @file Scl2c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SCL2C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL2C/Scl2cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Scl2c`.
      enum class Scl2cInternalVariables : size_t
      {
        IPX,     ///< \f$I_\mathrm{PU}\f$ Filtered active current of the underexcited branch (component base)
        IQU,     ///< \f$I_\mathrm{QU}\f$ Filtered reactive current of the underexcited branch
        IPO,     ///< \f$I_\mathrm{PO}\f$ Filtered active current of the overexcited branch (component base)
        IQO,     ///< \f$I_\mathrm{QO}\f$ Filtered reactive current of the overexcited branch
        VTF,     ///< \f$V_\mathrm{TF}\f$ Filtered terminal voltage
        IREFO,   ///< \f$I_\mathrm{ref,f}\f$ Filtered reference
        IPU,     ///< \f$I_\mathrm{pu}\f$ Filtered stator current (component base)
        TLIM,    ///< \f$T_\mathrm{lim}\f$ Timer level
        IRAMP,   ///< \f$I_\mathrm{ref}\f$ Ramped reference
        XIO,     ///< \f$x_\mathrm{IO}\f$ Integral state of the overexcited branch
        XDO,     ///< \f$x_\mathrm{DO}\f$ Derivative state of the overexcited branch
        X2O,     ///< \f$x_\mathrm{L2O}\f$ First lead-lag state of the overexcited branch
        X1O,     ///< \f$x_\mathrm{L1O}\f$ Second lead-lag state of the overexcited branch
        XIU,     ///< \f$x_\mathrm{IU}\f$ Integral state of the underexcited branch
        XDU,     ///< \f$x_\mathrm{DU}\f$ Derivative state of the underexcited branch
        X2U,     ///< \f$x_\mathrm{L2U}\f$ First lead-lag state of the underexcited branch
        X1U,     ///< \f$x_\mathrm{L1U}\f$ Second lead-lag state of the underexcited branch
        EO,      ///< \f$e_\mathrm{O}\f$ Error of the overexcited branch
        EU,      ///< \f$e_\mathrm{U}\f$ Error of the underexcited branch
        VPO,     ///< \f$V_\mathrm{PIDO}\f$ Limited PID controller output of the overexcited branch
        VLO,     ///< \f$V_\mathrm{L2O}\f$ Limited output of the first lead-lag of the overexcited branch
        VPU,     ///< \f$V_\mathrm{PIDU}\f$ Limited PID controller output of the underexcited branch
        VLU,     ///< \f$V_\mathrm{L2U}\f$ Limited output of the first lead-lag of the underexcited branch
        VSCL,    ///< \f$V_\mathrm{scl}\f$ Limiter output
        VSCLUEL, ///< \f$V_\mathrm{SCLuel}\f$ Output of the underexcited branch
        VSCLOEL, ///< \f$V_\mathrm{SCLoel}\f$ Output of the overexcited branch
      };

      /// External variables of a `Scl2c`.
      enum class Scl2cExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VR,
        VI,
      };

      enum class Scl2cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE SCL2C stator current limiter model with inverse-time and instantaneous limits.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Scl2c : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Scl2cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Scl2c, Scl2cData>;

        static constexpr auto IPX     = static_cast<size_t>(Scl2cInternalVariables::IPX);
        static constexpr auto IQU     = static_cast<size_t>(Scl2cInternalVariables::IQU);
        static constexpr auto IPO     = static_cast<size_t>(Scl2cInternalVariables::IPO);
        static constexpr auto IQO     = static_cast<size_t>(Scl2cInternalVariables::IQO);
        static constexpr auto VTF     = static_cast<size_t>(Scl2cInternalVariables::VTF);
        static constexpr auto IREFO   = static_cast<size_t>(Scl2cInternalVariables::IREFO);
        static constexpr auto IPU     = static_cast<size_t>(Scl2cInternalVariables::IPU);
        static constexpr auto TLIM    = static_cast<size_t>(Scl2cInternalVariables::TLIM);
        static constexpr auto IRAMP   = static_cast<size_t>(Scl2cInternalVariables::IRAMP);
        static constexpr auto XIO     = static_cast<size_t>(Scl2cInternalVariables::XIO);
        static constexpr auto XDO     = static_cast<size_t>(Scl2cInternalVariables::XDO);
        static constexpr auto X2O     = static_cast<size_t>(Scl2cInternalVariables::X2O);
        static constexpr auto X1O     = static_cast<size_t>(Scl2cInternalVariables::X1O);
        static constexpr auto XIU     = static_cast<size_t>(Scl2cInternalVariables::XIU);
        static constexpr auto XDU     = static_cast<size_t>(Scl2cInternalVariables::XDU);
        static constexpr auto X2U     = static_cast<size_t>(Scl2cInternalVariables::X2U);
        static constexpr auto X1U     = static_cast<size_t>(Scl2cInternalVariables::X1U);
        static constexpr auto EO      = static_cast<size_t>(Scl2cInternalVariables::EO);
        static constexpr auto EU      = static_cast<size_t>(Scl2cInternalVariables::EU);
        static constexpr auto VPO     = static_cast<size_t>(Scl2cInternalVariables::VPO);
        static constexpr auto VLO     = static_cast<size_t>(Scl2cInternalVariables::VLO);
        static constexpr auto VPU     = static_cast<size_t>(Scl2cInternalVariables::VPU);
        static constexpr auto VLU     = static_cast<size_t>(Scl2cInternalVariables::VLU);
        static constexpr auto VSCL    = static_cast<size_t>(Scl2cInternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Scl2cInternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Scl2cInternalVariables::VSCLOEL);

        static constexpr auto IR = static_cast<size_t>(Scl2cExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(Scl2cExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(Scl2cExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Scl2cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = SCL2C_MANIFEST;

        explicit Scl2c(const ModelDataT& data);
        ~Scl2c() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Inverse-time measure of a current.
        static __attribute__((always_inline)) inline ScalarT overload(ScalarT ratio, RealT exponent);

        /// Reactive part of the current reference.
        __attribute__((always_inline)) inline ScalarT reactiveReference(ScalarT total, ScalarT active) const;

        /// Resting state of a limited lag.
        static RealT restingState(RealT input, RealT lag, RealT lower, RealT upper);

        RealT vscl_{ZERO<RealT>};
        RealT vscluel_{ZERO<RealT>};
        RealT vscloel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT TB1oel_{ZERO<RealT>};
        RealT TC1oel_{ZERO<RealT>};
        RealT TB2oel_{ZERO<RealT>};
        RealT TC2oel_{ZERO<RealT>};
        RealT KPoel_{static_cast<RealT>(0.1)};
        RealT KIoel_{static_cast<RealT>(0.1)};
        RealT KDoel_{ZERO<RealT>};
        RealT TDoel_{static_cast<RealT>(0.1)};
        RealT VOELmax3_{ZERO<RealT>};
        RealT VOELmin3_{static_cast<RealT>(-0.2)};
        RealT VOELmax2_{ZERO<RealT>};
        RealT VOELmin2_{static_cast<RealT>(-0.2)};
        RealT VOELmax1_{ZERO<RealT>};
        RealT VOELmin1_{static_cast<RealT>(-0.2)};
        RealT TB1uel_{ZERO<RealT>};
        RealT TC1uel_{ZERO<RealT>};
        RealT TB2uel_{ZERO<RealT>};
        RealT TC2uel_{ZERO<RealT>};
        RealT KPuel_{static_cast<RealT>(0.1)};
        RealT KIuel_{static_cast<RealT>(0.1)};
        RealT KDuel_{ZERO<RealT>};
        RealT TDuel_{static_cast<RealT>(0.1)};
        RealT VUELmax3_{static_cast<RealT>(0.2)};
        RealT VUELmin3_{ZERO<RealT>};
        RealT VUELmax2_{static_cast<RealT>(0.2)};
        RealT VUELmin2_{ZERO<RealT>};
        RealT VUELmax1_{static_cast<RealT>(0.2)};
        RealT VUELmin1_{ZERO<RealT>};
        RealT Ireset_{static_cast<RealT>(100.0)};
        RealT TenOEL_{ZERO<RealT>};
        RealT TenUEL_{ZERO<RealT>};
        RealT Toff_{ZERO<RealT>};
        RealT ITHoff_{ZERO<RealT>};
        RealT TIQoel_{static_cast<RealT>(0.02)};
        RealT KIQoel_{ONE<RealT>};
        RealT TIPoel_{static_cast<RealT>(0.02)};
        RealT KIPoel_{ONE<RealT>};
        RealT TIQuel_{static_cast<RealT>(0.02)};
        RealT KIQuel_{ONE<RealT>};
        RealT TIPuel_{static_cast<RealT>(0.02)};
        RealT KIPuel_{ONE<RealT>};
        RealT TITscl_{static_cast<RealT>(0.02)};
        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT Iinst_{static_cast<RealT>(1.4)};
        RealT IinstUEL_{static_cast<RealT>(1.1)};
        RealT Ilim_{ONE<RealT>};
        RealT TAoel_{static_cast<RealT>(0.04)};
        RealT c1_{ONE<RealT>};
        RealT K1_{static_cast<RealT>(-1.0)};
        RealT c2_{static_cast<RealT>(2.0)};
        RealT K2_{ONE<RealT>};
        RealT VINVmax_{static_cast<RealT>(10.0)};
        RealT VINVmin_{static_cast<RealT>(-1.0)};
        RealT Fixedru_{ZERO<RealT>};
        RealT Fixedrd_{ZERO<RealT>};
        RealT TSCL_{static_cast<RealT>(30.0)};
        RealT Tmax_{static_cast<RealT>(33.0)};
        RealT Tmin_{ZERO<RealT>};
        RealT KFB_{ZERO<RealT>};
        IdxT  SW1_{0};
        RealT Krd_{static_cast<RealT>(-1.0)};
        RealT Kru_{ONE<RealT>};
        RealT KZRU_{static_cast<RealT>(0.99)};
        RealT TVTscl_{static_cast<RealT>(0.02)};
        RealT VTmin_{static_cast<RealT>(0.9)};
        RealT VTreset_{static_cast<RealT>(0.8)};
        RealT IQminOEL_{ZERO<RealT>};
        RealT IQmaxUEL_{ZERO<RealT>};
        RealT KPref_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT inv_on_{ZERO<RealT>};
        RealT kT_{ZERO<RealT>};
        RealT pref_on_{ZERO<RealT>};
        RealT Imin_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
