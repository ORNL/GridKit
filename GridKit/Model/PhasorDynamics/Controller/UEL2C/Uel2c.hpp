/**
 * @file Uel2c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UEL2C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Uel2c`.
      enum class Uel2cInternalVariables : size_t
      {
        VTF,  ///< \f$V_\mathrm{TF}\f$ Filtered terminal voltage
        PN,   ///< \f$P_\mathrm{n}\f$ Filtered normalized active power (component base)
        QTF,  ///< \f$Q_\mathrm{TF}\f$ Filtered reactive power (component base)
        QREF, ///< \f$Q_\mathrm{REF}\f$ Filtered reactive-power limit (component base)
        XADJ, ///< \f$x_\mathrm{adj}\f$ Adjustable gain reduction
        XFB,  ///< \f$x_\mathrm{FB}\f$ Filtered regulator feedback
        XUI,  ///< \f$x_\mathrm{UI}\f$ PI controller integral state
        X1,   ///< \f$x_1\f$ First lead-lag state
        X2,   ///< \f$x_2\f$ Second lead-lag state
        PABS, ///< \f$P_\mathrm{abs}\f$ Magnitude of the normalized active power (component base)
        QN,   ///< \f$Q_\mathrm{n}\f$ Normalized reactive-power limit (component base)
        EU,   ///< \f$e_U\f$ Limiter error
        VUI,  ///< \f$V_\mathrm{UI}\f$ Limited PI controller output
        VL1,  ///< \f$V_\mathrm{L1}\f$ Limited output of the first lead-lag
        VUEL, ///< \f$V_\mathrm{uel}\f$ Limiter output
      };

      /// External variables of a `Uel2c`.
      enum class Uel2cExternalVariables : size_t
      {
        IR,  ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,  ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VF,  ///< \f$V_F\f$ Excitation-system stabilizer signal
        VFB, ///< \f$V_\mathrm{FB}\f$ Regulator feedback signal
        VR,
        VI,
      };

      enum class Uel2cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE UEL2C under-excitation limiter model with a multi-segment characteristic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uel2c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Uel2cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uel2c, Uel2cData>;

        static constexpr auto VTF  = static_cast<size_t>(Uel2cInternalVariables::VTF);
        static constexpr auto PN   = static_cast<size_t>(Uel2cInternalVariables::PN);
        static constexpr auto QTF  = static_cast<size_t>(Uel2cInternalVariables::QTF);
        static constexpr auto QREF = static_cast<size_t>(Uel2cInternalVariables::QREF);
        static constexpr auto XADJ = static_cast<size_t>(Uel2cInternalVariables::XADJ);
        static constexpr auto XFB  = static_cast<size_t>(Uel2cInternalVariables::XFB);
        static constexpr auto XUI  = static_cast<size_t>(Uel2cInternalVariables::XUI);
        static constexpr auto X1   = static_cast<size_t>(Uel2cInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(Uel2cInternalVariables::X2);
        static constexpr auto PABS = static_cast<size_t>(Uel2cInternalVariables::PABS);
        static constexpr auto QN   = static_cast<size_t>(Uel2cInternalVariables::QN);
        static constexpr auto EU   = static_cast<size_t>(Uel2cInternalVariables::EU);
        static constexpr auto VUI  = static_cast<size_t>(Uel2cInternalVariables::VUI);
        static constexpr auto VL1  = static_cast<size_t>(Uel2cInternalVariables::VL1);
        static constexpr auto VUEL = static_cast<size_t>(Uel2cInternalVariables::VUEL);

        static constexpr auto IR  = static_cast<size_t>(Uel2cExternalVariables::IR);
        static constexpr auto II  = static_cast<size_t>(Uel2cExternalVariables::II);
        static constexpr auto VF  = static_cast<size_t>(Uel2cExternalVariables::VF);
        static constexpr auto VFB = static_cast<size_t>(Uel2cExternalVariables::VFB);
        static constexpr auto VR  = static_cast<size_t>(Uel2cExternalVariables::VR);
        static constexpr auto VI  = static_cast<size_t>(Uel2cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = UEL2C_MANIFEST;

        explicit Uel2c(const ModelDataT& data);
        ~Uel2c() override;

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

        /// Reactive-power limit of the characteristic.
        __attribute__((always_inline)) inline ScalarT limitCurve(ScalarT power) const;

        /// Resting state of a limited lag.
        static RealT restingState(RealT input, RealT lag, RealT lower, RealT upper);

        RealT vuel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vf_{ZERO<RealT>};
        RealT vfb_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tup_{static_cast<RealT>(5.0)};
        RealT Tuq_{ZERO<RealT>};
        RealT Tuv_{static_cast<RealT>(5.0)};
        RealT Vbias_{ONE<RealT>};
        IdxT  K1_{2};
        IdxT  K2_{2};
        RealT Kuf_{ZERO<RealT>};
        RealT TQref_{ZERO<RealT>};
        RealT Kfix_{ONE<RealT>};
        RealT Tadj_{static_cast<RealT>(3.0)};
        IdxT  SW1_{1};
        RealT Kui_{static_cast<RealT>(0.5)};
        RealT Kul_{static_cast<RealT>(0.8)};
        RealT Vuimax_{static_cast<RealT>(0.25)};
        RealT Vuimin_{ZERO<RealT>};
        RealT Tu1_{ZERO<RealT>};
        RealT Tu2_{ZERO<RealT>};
        RealT Tu3_{ZERO<RealT>};
        RealT Tu4_{ZERO<RealT>};
        RealT VUELmax1_{static_cast<RealT>(0.25)};
        RealT VUELmin1_{ZERO<RealT>};
        RealT VUELmax2_{static_cast<RealT>(0.25)};
        RealT VUELmin2_{ZERO<RealT>};
        RealT Kfb_{ZERO<RealT>};
        RealT TuL_{ZERO<RealT>};
        RealT Xq_{static_cast<RealT>(1.7)};
        RealT P0_{ZERO<RealT>};
        RealT Q0_{static_cast<RealT>(-0.31)};
        RealT P1_{static_cast<RealT>(0.3)};
        RealT Q1_{static_cast<RealT>(-0.31)};
        RealT P2_{static_cast<RealT>(0.6)};
        RealT Q2_{static_cast<RealT>(-0.28)};
        RealT P3_{static_cast<RealT>(0.9)};
        RealT Q3_{static_cast<RealT>(-0.21)};
        RealT P4_{static_cast<RealT>(1.02)};
        RealT Q4_{ZERO<RealT>};
        RealT P5_{ZERO<RealT>};
        RealT Q5_{ZERO<RealT>};
        RealT P6_{ZERO<RealT>};
        RealT Q6_{ZERO<RealT>};
        RealT P7_{ZERO<RealT>};
        RealT Q7_{ZERO<RealT>};
        RealT P8_{ZERO<RealT>};
        RealT Q8_{ZERO<RealT>};
        RealT P9_{ZERO<RealT>};
        RealT Q9_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT umin_{ZERO<RealT>};
        RealT k11_{ZERO<RealT>};
        RealT k12_{ZERO<RealT>};
        RealT k21_{ZERO<RealT>};
        RealT k22_{ZERO<RealT>};
        RealT adj_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
