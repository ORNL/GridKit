/**
 * @file Ccomp4.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CCOMP4 controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/CCOMP4/Ccomp4Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Ccomp4`.
      enum class Ccomp4InternalVariables : size_t
      {
        VC, ///< \f$V_c\f$ Compensation voltage
        EC, ///< \f$E_C\f$ Compensated terminal voltage magnitude
      };

      /// External variables of a `Ccomp4`.
      enum class Ccomp4ExternalVariables : size_t
      {
        IR,  ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,  ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IR2, ///< \f$I_{r2}\f$ Terminal current of unit 2, real component on system base
        II2, ///< \f$I_{i2}\f$ Terminal current of unit 2, imaginary component on system base
        IR3, ///< \f$I_{r3}\f$ Terminal current of unit 3, real component on system base
        II3, ///< \f$I_{i3}\f$ Terminal current of unit 3, imaginary component on system base
        IR4, ///< \f$I_{r4}\f$ Terminal current of unit 4, real component on system base
        II4, ///< \f$I_{i4}\f$ Terminal current of unit 4, imaginary component on system base
        VR,  ///< \f$V_r\f$ Terminal voltage, real component
        VI,  ///< \f$V_i\f$ Terminal voltage, imaginary component
        VR2, ///< \f$V_{r2}\f$ Terminal voltage of unit 2, real component
        VI2, ///< \f$V_{i2}\f$ Terminal voltage of unit 2, imaginary component
        VR3, ///< \f$V_{r3}\f$ Terminal voltage of unit 3, real component
        VI3, ///< \f$V_{i3}\f$ Terminal voltage of unit 3, imaginary component
        VR4, ///< \f$V_{r4}\f$ Terminal voltage of unit 4, real component
        VI4, ///< \f$V_{i4}\f$ Terminal voltage of unit 4, imaginary component
      };

      enum class Ccomp4CouplingTerms : size_t
      {
      };

      /**
       * @brief CCOMP4 is the voltage compensator of a machine that shares its terminal bus with up to three sister units.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ccomp4 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ccomp4Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ccomp4, Ccomp4Data>;

        static constexpr auto VC = static_cast<size_t>(Ccomp4InternalVariables::VC);
        static constexpr auto EC = static_cast<size_t>(Ccomp4InternalVariables::EC);

        static constexpr auto IR  = static_cast<size_t>(Ccomp4ExternalVariables::IR);
        static constexpr auto II  = static_cast<size_t>(Ccomp4ExternalVariables::II);
        static constexpr auto IR2 = static_cast<size_t>(Ccomp4ExternalVariables::IR2);
        static constexpr auto II2 = static_cast<size_t>(Ccomp4ExternalVariables::II2);
        static constexpr auto IR3 = static_cast<size_t>(Ccomp4ExternalVariables::IR3);
        static constexpr auto II3 = static_cast<size_t>(Ccomp4ExternalVariables::II3);
        static constexpr auto IR4 = static_cast<size_t>(Ccomp4ExternalVariables::IR4);
        static constexpr auto II4 = static_cast<size_t>(Ccomp4ExternalVariables::II4);
        static constexpr auto VR  = static_cast<size_t>(Ccomp4ExternalVariables::VR);
        static constexpr auto VI  = static_cast<size_t>(Ccomp4ExternalVariables::VI);
        static constexpr auto VR2 = static_cast<size_t>(Ccomp4ExternalVariables::VR2);
        static constexpr auto VI2 = static_cast<size_t>(Ccomp4ExternalVariables::VI2);
        static constexpr auto VR3 = static_cast<size_t>(Ccomp4ExternalVariables::VR3);
        static constexpr auto VI3 = static_cast<size_t>(Ccomp4ExternalVariables::VI3);
        static constexpr auto VR4 = static_cast<size_t>(Ccomp4ExternalVariables::VR4);
        static constexpr auto VI4 = static_cast<size_t>(Ccomp4ExternalVariables::VI4);

      public:
        static constexpr const auto& manifest = CCOMP4_MANIFEST;

        explicit Ccomp4(const ModelDataT& data);
        ~Ccomp4() override;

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

        const BusPort<ScalarT, IdxT>& unitBus(Ccomp4Buses unit) const;

        __attribute__((always_inline)) inline ScalarT magnitude(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT reactiveCurrent(ScalarT vr, ScalarT vi, ScalarT ir, ScalarT ii) const;

        RealT ec_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT ir3_{ZERO<RealT>};
        RealT ii3_{ZERO<RealT>};
        RealT ir4_{ZERO<RealT>};
        RealT ii4_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K1_{static_cast<RealT>(0.08)};
        RealT K2_{static_cast<RealT>(0.13)};
        RealT K3_{ZERO<RealT>};
        RealT K4_{ZERO<RealT>};
        RealT Kc_{ONE<RealT>};
        RealT T_{static_cast<RealT>(0.01)};
        RealT Vmax_{static_cast<RealT>(0.2)};
        RealT Vmin_{static_cast<RealT>(-0.2)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
